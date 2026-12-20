#ifndef windkesselState_H
#define windkesselState_H

namespace Foam
{

// One capacitor per outlet. Only the last trial at a physical time level
// becomes the starting pressure for the next level.
template<class Scalar, class Index>
class windkesselState
{
    Index timeIndex_;
    bool started_;
    Scalar previous_;
    Scalar current_;

public:
    windkesselState(const Scalar pc, const Index timeIndex)
    :
        timeIndex_(timeIndex),
        started_(false),
        previous_(pc),
        current_(pc)
    {}

    Scalar pressure() const
    {
        return current_;
    }

    bool atInitialTime(const Index timeIndex) const
    {
        return !started_ && timeIndex == timeIndex_;
    }

    Scalar update
    (
        const Index timeIndex,
        const Scalar dt,
        const Scalar flow,
        const Scalar Rp,
        const Scalar C,
        const Scalar downstream
    )
    {
        if (timeIndex != timeIndex_)
        {
            previous_ = current_;
            timeIndex_ = timeIndex;
            started_ = true;
        }

        // Evaluating the initial or restart field consumes no physical time.
        if (started_)
        {
            const Scalar outflow = (previous_ - downstream)/Rp;
            current_ = previous_ + (flow - outflow)*dt/C;
        }
        return current_;
    }
};

} // namespace Foam

#endif
