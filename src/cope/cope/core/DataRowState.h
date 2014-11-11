/// @file   DataRowState.h
/// @author Tomas Kral, ECMWF, 2011

#ifndef cope_core_DataRowState_H
#define cope_core_DataRowState_H

#include <stdint.h>

namespace cope {

/*! Represents state of data row.
 *
 *  @ingroup core
 */
class DataRowState
{
public:
    enum Flag
    {
        UNUSED = 0x01,
        DETACHED = 0x02,
        REMOVED = 0x04,
        NULLED = 0x08,
    };

    explicit DataRowState(Flag flag) : state_(flag) {}

    operator Flag() const { return static_cast<Flag>(state_); }

    bool operator==(Flag flag) const { return state_ == (uint64_t)flag; }
    bool operator!=(Flag flag) const { return state_ != (uint64_t)flag; }
    void operator|=(Flag flag) { state_ |= flag; }

    void set(Flag flag) { state_ |= flag; }
    void reset(Flag flag) { state_ &= (~flag); }
    void reset() { state_ = 0; }
    bool has(Flag flag) const { return (state_ & flag) == (uint64_t)flag; }

    friend Flag operator|(Flag one, Flag two)
    {
        return static_cast<Flag>((uint64_t)one | (uint64_t)two);
    }

private:
    uint64_t state_;
};

} // namespace cope

#endif // cope_core_DataRowState_H
