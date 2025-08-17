#ifndef windkesselPressureFvPatchField_H
#define windkesselPressureFvPatchField_H

#include "fixedValueFvPatchField.H"
#include "dictionary.H"
#include "volFields.H"
#include "fvMesh.H"

namespace Foam
{

template<class Type>
class windkesselPressureFvPatchField
:
    public fixedValueFvPatchField<Type>
{
protected:

    // 3-element Windkessel parameters
    scalar Rp_;
    scalar C_;
    scalar Rc_;
    scalar P_downstream_;

    // history state
    scalar initialPC_;
    scalar P_C_old_;
    scalar Q_old_;
    

public:

    TypeName("windkesselPressure");

    // constructors
    windkesselPressureFvPatchField
    (
        const fvPatch&,
        const DimensionedField<Type, volMesh>&
    );

    windkesselPressureFvPatchField
    (
        const fvPatch&,
        const DimensionedField<Type, volMesh>&,
        const dictionary&
    );

    // mapping + copy ctors
    windkesselPressureFvPatchField
    (
        const windkesselPressureFvPatchField<Type>&,
        const fvPatch&,
        const DimensionedField<Type, volMesh>&,
        const fvPatchFieldMapper&
    );

    windkesselPressureFvPatchField
    (
        const windkesselPressureFvPatchField<Type>&
    );

    windkesselPressureFvPatchField
    (
        const windkesselPressureFvPatchField<Type>&,
        const DimensionedField<Type, volMesh>&
    );

    // clone
    virtual tmp<fvPatchField<Type>> clone() const
    {
        return tmp<fvPatchField<Type>>
        (
            new windkesselPressureFvPatchField<Type>(*this)
        );
    }

    virtual tmp<fvPatchField<Type>> clone
    (
        const DimensionedField<Type, volMesh>& iF
    ) const
    {
        return tmp<fvPatchField<Type>>
        (
            new windkesselPressureFvPatchField<Type>(*this, iF)
        );
    }

    // boundary‐condition update & write
    virtual void updateCoeffs();
    virtual void write(Ostream& os) const override;

};

} // namespace Foam

#endif
