/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     Manipulation   |
-------------------------------------------------------------------------------
    Custom Boundary Condition for 3-Element Windkessel Model
\*---------------------------------------------------------------------------*/

#include "windkesselPressureFvPatchField.H"
#include "fvPatch.H"
#include "volFields.H"
#include "PstreamReduceOps.H"
#include "Time.H"
#include "IOstreams.H"
#include "dictionary.H"
#include "fvPatchField.H"
#include "fixedValueFvPatchField.H"
#include "token.H"
#include <cmath>
#include <limits>

namespace Foam
{

template<class Type>
windkesselPressureFvPatchField<Type>::windkesselPressureFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF
)
:
    fixedValueFvPatchField<Type>(p, iF),
    Rp_(0.0), C_(0.0), Rc_(0.0),
    P_downstream_(0.0),
    initialPC_(10.0),
    state_(initialPC_, this->db().time().timeIndex())
{}

template<class Type>
windkesselPressureFvPatchField<Type>::windkesselPressureFvPatchField
(
    const windkesselPressureFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<Type>(ptf, p, iF, mapper),
    Rp_(ptf.Rp_), C_(ptf.C_), Rc_(ptf.Rc_),
    P_downstream_(ptf.P_downstream_), initialPC_(ptf.initialPC_),
    state_(ptf.state_)
{}

template<class Type>
windkesselPressureFvPatchField<Type>::windkesselPressureFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<Type>(p, iF, dict),
    Rp_(readScalar(dict.lookup("Rp"))),
    C_(readScalar(dict.lookup("C"))),
    Rc_(readScalar(dict.lookup("Rc"))),
    P_downstream_(dict.lookupOrDefault<scalar>("P_downstream", 0.0)),
    initialPC_(dict.lookupOrDefault<scalar>("initialPC", scalar(10.0))),
    state_
    (
        dict.lookupOrDefault<scalar>("capacitorPressure", initialPC_),
        this->db().time().timeIndex()
    )
{
    if
    (
        !std::isfinite(Rp_) || Rp_ <= 0
     || !std::isfinite(C_) || C_ <= 0
     || !std::isfinite(Rc_) || Rc_ < 0
     || !std::isfinite(P_downstream_) || !std::isfinite(initialPC_)
     || !std::isfinite(state_.pressure())
    )
    {
        FatalErrorInFunction
            << "Invalid Windkessel parameters on patch " << p.name() << nl
            << "  Rp: " << Rp_ << ", C: " << C_ << ", Rc: " << Rc_
            << ", P_downstream: " << P_downstream_
            << ", initialPC: " << initialPC_
            << ", capacitorPressure: " << state_.pressure()
            << exit(FatalError);
    }
}

template<class Type>
windkesselPressureFvPatchField<Type>::windkesselPressureFvPatchField
(
    const windkesselPressureFvPatchField<Type>& ptf
)
:
    fixedValueFvPatchField<Type>(ptf),
    Rp_(ptf.Rp_), C_(ptf.C_), Rc_(ptf.Rc_),
    P_downstream_(ptf.P_downstream_),
    initialPC_(ptf.initialPC_),
    state_(ptf.state_)
{}

template<class Type>
windkesselPressureFvPatchField<Type>::windkesselPressureFvPatchField
(
    const windkesselPressureFvPatchField<Type>& ptf,
    const DimensionedField<Type, volMesh>& iF
)
:
    fixedValueFvPatchField<Type>(ptf, iF),
    Rp_(ptf.Rp_), C_(ptf.C_), Rc_(ptf.Rc_),
    P_downstream_(ptf.P_downstream_),
    initialPC_(ptf.initialPC_),
    state_(ptf.state_)
{}

//**************************************************************//

template<class Type>
void windkesselPressureFvPatchField<Type>::updateCoeffs()
{
    if (this->updated()) return;

    const Time& time = this->db().time();
    const label timeIndex = time.timeIndex();
    if (state_.atInitialTime(timeIndex))
    {
        // Retain the loaded patch value until the solver advances time.
        fixedValueFvPatchField<Type>::updateCoeffs();
        return;
    }

    const scalar dt = time.deltaTValue();
    const fvPatch& p = this->patch();
    // Forward Euler requires |1 - dt/(Rp C)| < 1 for capacitor decay.
    if (!std::isfinite(dt) || dt <= 0 || dt >= 2*Rp_*C_)
    {
        FatalErrorInFunction
            << "Windkessel on patch " << p.name()
            << " requires 0 < deltaT < 2*Rp*C. Got deltaT = " << dt
            << ", Rp*C = " << Rp_*C_
            << exit(FatalError);
    }

    const auto& Upf = p.lookupPatchField<volVectorField, vector>("U");
    const vectorField& Sf = p.Sf();
    scalar Q = 0;
    forAll(Upf, i)
    {
        Q += Upf[i] & Sf[i];
    }
    // Every rank participates, including ranks with no faces on this patch.
    reduce(Q, sumOp<scalar>());

    const scalar pc = state_.update(timeIndex, dt, Q, Rp_, C_, P_downstream_);
    const scalar pressure = pc + Rc_*Q;
    if (!std::isfinite(pc) || !std::isfinite(pressure))
    {
        FatalErrorInFunction
            << "Non-finite Windkessel pressure on " << p.name()
            << " at time index " << timeIndex << ", Q = " << Q
            << exit(FatalError);
    }

    this->operator==(Type(pressure));
    fixedValueFvPatchField<Type>::updateCoeffs();
}

template<class Type>
void windkesselPressureFvPatchField<Type>::write(Ostream& os) const
{
    // Preserve the scalar coefficients and state across ASCII restarts.
    const auto precision = os.precision();
    os.precision(std::numeric_limits<scalar>::max_digits10);
    fixedValueFvPatchField<Type>::write(os);
    os.writeKeyword("Rp")           << Rp_            << token::END_STATEMENT << nl;
    os.writeKeyword("Rc")           << Rc_            << token::END_STATEMENT << nl;
    os.writeKeyword("C")            << C_             << token::END_STATEMENT << nl;
    os.writeKeyword("P_downstream") << P_downstream_  << token::END_STATEMENT << nl;
    os.writeKeyword("initialPC")    << initialPC_     << token::END_STATEMENT << nl;
    os.writeKeyword("capacitorPressure")
        << state_.pressure() << token::END_STATEMENT << nl;
    os.precision(precision);
}
} // namespace Foam

// ---- registration (end of file) -------------------
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"   // for fvPatchScalarField

namespace Foam
{
    // 1) Provide the missing static member for the scalar specialization
    template<>
    const word windkesselPressureFvPatchField<scalar>::typeName("windkesselPressure");

    // Non-templated alias for the scalar specialization used by p
    typedef windkesselPressureFvPatchField<scalar>
        windkesselPressureFvPatchScalarField;

    // Register the DICTIONARY ctor in the fvPatchScalarField table
    addToRunTimeSelectionTable
    (
        fvPatchScalarField,
        windkesselPressureFvPatchScalarField,
        dictionary
    );

    addToRunTimeSelectionTable(
        fvPatchScalarField,
        windkesselPressureFvPatchScalarField,
        patch
    );

    addToRunTimeSelectionTable(
        fvPatchScalarField,
        windkesselPressureFvPatchScalarField,
        patchMapper
    );
} // namespace Foam

// ************************************************************************* //


// ************************************************************************* //


