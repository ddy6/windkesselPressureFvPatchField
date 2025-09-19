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
#include "surfaceFields.H"
#include "Time.H"
#include "IOstreams.H"
#include "dictionary.H"
#include "fvPatchField.H"
#include "fixedValueFvPatchField.H"
#include "token.H"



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
    P_C_old_(0.0), Q_old_(0.0)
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
    P_C_old_(ptf.P_C_old_), Q_old_(ptf.Q_old_)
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
    // When reconstructing from a time dir, use the written 'initialPC' as a seed:
    P_C_old_(dict.lookupOrDefault<scalar>("initialPC", initialPC_)),
    Q_old_(0.0)
{
    if (Rp_ <= 0 || C_ <= 0 || Rc_ < 0)
    {
        FatalErrorInFunction
            << "Invalid Windkessel parameters:\n"
            << "  Rp: " << Rp_ << ", C: " << C_ << ", Rc: " << Rc_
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
    P_C_old_(ptf.P_C_old_), Q_old_(ptf.Q_old_)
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
    P_C_old_(ptf.P_C_old_), Q_old_(ptf.Q_old_)
{}

//**************************************************************//

template<class Type>
void windkesselPressureFvPatchField<Type>::updateCoeffs()
{
    if (this->updated()) return;

    const scalar dt = this->db().time().deltaTValue();
    const fvPatch& p = this->patch();
    const auto& Upf =
        p.lookupPatchField<volVectorField, vector>("U");
    const auto& Sf = p.boundaryMesh().mesh().Sf();

    scalar Q = 0;
    label startFace = p.start();
    forAll(p.faceCells(), i)
    {
        Q += (Upf[i] & Sf[startFace + i]);
    }

    scalar P_Rc    = Rc_*Q;
    scalar Q_Rp    = (P_C_old_ - P_downstream_)/Rp_;
    scalar Q_C     = Q - Q_Rp;
    scalar P_C_new = P_C_old_ + (Q_C*dt/C_);

    Type Pval = P_Rc + P_C_new;
    this->operator==(Pval);

    fixedValueFvPatchField<Type>::updateCoeffs();

    P_C_old_ = P_C_new;
    Q_old_   = Q;
}

template<class Type>
void Foam::windkesselPressureFvPatchField<Type>::write(Ostream& os) const
{
    // Write base entries (type, value header, etc.)
    fixedValueFvPatchField<Type>::write(os);

    // Write your coefficients with proper keywords and semicolons
    os.writeKeyword("Rp")           << Rp_            << token::END_STATEMENT << nl;
    os.writeKeyword("Rc")           << Rc_            << token::END_STATEMENT << nl;
    os.writeKeyword("C")            << C_             << token::END_STATEMENT << nl;
    os.writeKeyword("P_downstream") << P_downstream_  << token::END_STATEMENT << nl;

    // Write the configured initial capacitor pressure (not the evolving state)
    os.writeKeyword("initialPC")    << initialPC_     << token::END_STATEMENT << nl;

    // Finally the patch field values
    this->writeEntry("value", os);
}
// Close the long namespace that wraps your method definitions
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


