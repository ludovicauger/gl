//! @file   Accessors.h
//! @author Tomas Kral, ECMWF, 2011

#ifndef cope_utils_Accessors_H
#define cope_utils_Accessors_H

#include <string>

#include "oda.h"

namespace cope {

/*! The ColumnAccessor class template is a base class for column accessors.
 * 
 *  Column accessors are helper classes meant to provide a convenient access to
 *  column values.
 */
template <typename DerivedAccessor>
class ColumnAccessor
{
public:
    ColumnAccessor(unsigned int columnIndex, const char* columnName);

    virtual ~ColumnAccessor();

    void copy(const DerivedAccessor& other)
    {
        this->pointer_ = other.pointer_;
        ASSERT(this->index_ == other.index_);
    }

    void wrap(double* data)
    { this->pointer_ = data + this->index_; }

    //! Returns column index associated with the accessor.
    unsigned int columnIndex() const { return this->index_; }

    //! Returns column name associated with the accessor.
    const char* columnName() const { return this->name_; }

protected:
    double* pointer_;
    unsigned int index_;
    const char* name_;
};

class ValueAccessor : public ColumnAccessor<ValueAccessor>
{
public:
    ValueAccessor(unsigned int columnIndex, const char* columnName);

    ~ValueAccessor();

    operator int() const
    { return static_cast<int>(*this->pointer_); }

    operator double&()
    { return static_cast<double&>(*this->pointer_); }

    operator const double&() const
    { return static_cast<const double&>(*this->pointer_); }

    void operator()(double value)
    { *this->pointer_ = value; }

    ValueAccessor& operator=(double value)
    { *this->pointer_ = value; return *this; }

    ValueAccessor& operator=(const ValueAccessor& other)
    { *this->pointer_ = *other.pointer_; return *this; }

    ValueAccessor& operator+=(double value)
    { *this->pointer_ += value; return *this; }

    ValueAccessor& operator-=(double value)
    { *this->pointer_ -= value; return *this; }

    ValueAccessor& operator*=(double value)
    { *this->pointer_ *= value; return *this; }

    ValueAccessor& operator/=(double value)
    { *this->pointer_ /= value; return *this; }

    friend double operator+(const ValueAccessor& accessor, double value)
    { return *accessor.pointer_ + value; }

    friend double operator-(const ValueAccessor& accessor, double value)
    { return *accessor.pointer_ - value; }

    friend double operator*(const ValueAccessor& accessor, double value)
    { return *accessor.pointer_ * value; }

    friend double operator/(const ValueAccessor& accessor, double value)
    { return *accessor.pointer_ / value; }

    friend bool operator==(const ValueAccessor& accessor, double value)
    { return *accessor.pointer_ == value; }

    friend bool operator!=(const ValueAccessor& accessor, double value)
    { return *accessor.pointer_ != value; }

    friend std::ostream& operator<<(std::ostream& stream,
            const ValueAccessor& accessor);
};

//! Provides convenient access to the values of string columns.

class StringAccessor : public ColumnAccessor<StringAccessor>
{
public:
    StringAccessor(unsigned int columnIndex, const char* columnName);

    ~StringAccessor();

    operator char*()
    { return reinterpret_cast<char*>(this->pointer_); }

    operator const char*() const
    { return reinterpret_cast<const char*>(this->pointer_); }

    operator std::string() const
    { return std::string(reinterpret_cast<const char*>(this->pointer_)); }

    void operator()(const char* value)
    { *this->pointer_ = *reinterpret_cast<const double*>(value); }

    void operator()(const std::string& value)
    { *this->pointer_ = *reinterpret_cast<const double*>(value.c_str()); }

    StringAccessor& operator=(const char* value)
    {
        *this->pointer_ = *reinterpret_cast<const double*>(value);
        return *this;
    }

    StringAccessor& operator=(const std::string& value)
    {
        *this->pointer_ = *reinterpret_cast<const double*>(value.c_str());
        return *this;
    }

    StringAccessor& operator=(const StringAccessor& other)
    { *this->pointer_ = *other.pointer_; return *this; }

    /// @todo Account for the fact that strings in columns do not end with \n character.
    friend bool operator==(const StringAccessor& accessor, const char* value)
    { return *accessor.pointer_ == *reinterpret_cast<const double*>(value); }

    /// @todo: Account for the fact that strings in columns do not end with \n character.
    friend bool operator!=(const StringAccessor& accessor, const char* value)
    { return *accessor.pointer_ != *reinterpret_cast<const double*>(value); }

    friend std::ostream& operator<<(std::ostream& stream,
            const StringAccessor& accessor);
};

//! Provides convenient access to the values of code columns.

class CodeAccessor : public ColumnAccessor<CodeAccessor>
{
public:
    CodeAccessor(unsigned int columnIndex, const char* columnName);

    ~CodeAccessor();

    operator int() const
    { return static_cast<int>(*this->pointer_); }

    CodeAccessor& operator=(int value)
    { *this->pointer_ = value; return *this; }

    CodeAccessor& operator=(const CodeAccessor& other)
    { *this->pointer_ = *other.pointer_; return *this; }

    friend bool operator==(const CodeAccessor& accessor, int value)
    { return *accessor.pointer_ == value; }

    friend bool operator==(const CodeAccessor& accessor, long int value)
    { return *accessor.pointer_ == value; }

    friend bool operator!=(const CodeAccessor& accessor, int value)
    { return *accessor.pointer_ != value; }

    friend bool operator!=(const CodeAccessor& accessor, long int value)
    { return *accessor.pointer_ != value; }

    friend bool operator>(const CodeAccessor& accessor, int value)
    { return *accessor.pointer_ > value; }

    friend bool operator>=(const CodeAccessor& accessor, int value)
    { return *accessor.pointer_ >= value; }

    friend bool operator<(const CodeAccessor& accessor, int value)
    { return *accessor.pointer_ < value; }

    friend bool operator<=(const CodeAccessor& accessor, int value)
    { return *accessor.pointer_ <= value; }

    friend std::ostream& operator<<(std::ostream& stream,
            const CodeAccessor& accessor);
};

//! Provides convenient access to the flags of bit-field columns.

class BitfieldAccessor : public ColumnAccessor<BitfieldAccessor>
{
public:
    //! Creates a new BitfieldAccessor object.
    BitfieldAccessor(unsigned int columnIndex, const char* columnName);

    //! Destroys BitfieldAccessor object.
    ~BitfieldAccessor();

    //! Casts the column value to @c int type.
    operator int() const
    { return static_cast<int>(*this->pointer_); }

    //! Assigns given @p flag value to the column.
    BitfieldAccessor& operator=(unsigned long long flag)
    {
        *this->pointer_ = flag;
        return *this;
    }

    //! Assigns flag value from the @p other BitfieldAccessor object.
    //! @note The assign operator of accessor classes @e does @e not copy the
    //! accessor object itself but the underlying column value. To copy the whole
    //! accessor object use the copy() method.

    BitfieldAccessor& operator=(const BitfieldAccessor& other)
    { *this->pointer_ = *other.pointer_; return *this; }

    //! In-place bitwise @c AND operator.
    BitfieldAccessor& operator&=(unsigned long long flag)
    {
        *this->pointer_ = static_cast<unsigned long long>(*this->pointer_) & flag;
        return *this;
    }

    //! In-place bitwise @c OR operator.
    BitfieldAccessor& operator|=(unsigned long long flag)
    {
        *this->pointer_ = static_cast<unsigned long long>(*this->pointer_) | flag;
        return *this;
    }

    //! In-place bitwise @c XOR operator.
    BitfieldAccessor& operator^=(unsigned long long flag)
    {
        *this->pointer_ = static_cast<unsigned long long>(*this->pointer_) ^ flag;
        return *this;
    }

    //! Sets bits specified by the given @p flag.
    BitfieldAccessor& set(unsigned long long flag)
    {
        *this->pointer_ = static_cast<unsigned long long>(*this->pointer_) | flag;
        return *this;
    }

    //! Resets (zeros) bits specified by the given @p flag.
    BitfieldAccessor& reset(unsigned long long flag)
    {
        *this->pointer_ = static_cast<unsigned long long>(*this->pointer_) & (~flag);
        return *this;
    }

    //! Resets (zeros) all bits in the bitfield column.
    BitfieldAccessor& reset()
    {
        *this->pointer_ = 0;
        return *this;
    }

    //! Returns @c true if all bits specified by the given @p flag are set.
    bool has(unsigned long long flag)
    {
        return (static_cast<unsigned long long>(*this->pointer_) && flag) == flag;
    }

    friend std::ostream& operator<<(std::ostream& stream,
            const BitfieldAccessor& accessor);
};

struct NullAccessor {};

template <typename NextAccessor>
struct DummyAccessor : public NextAccessor
{
    DummyAccessor() {}
    DummyAccessor(const odb::MetaData& metaData) {}
    void copy(const DummyAccessor& other) {}
    void wrap(double* data) {}
};

/*! A helper class template to make a specialized entry types.
 *
 *  An entry represents a proxy for the actual row of data. It provides
 *  accessors that can be used to access values of particular columns.  The
 *  accessors of each entry can be specified via the template arguments of the
 *  EntryMaker class template.
 *
 *  This short code snippet briefly demonstrates how to make a new entry type
 *  and use its accessors to set the associated column values.
 *
 *  @code
 *  typedef EntryMaker<ObsValueAccessor, DatumStatusAccessor> Entry;
 *  Entry entry(metaData);
 *  entry.wrap(data);
 *  entry.obsValue() = odb::MISSING_VALUE_REAL;
 *  entry.datumStatus() |= DatumStatus::REJECTED;
 *  @endcode
 *
 *  @ingroup utils
 */
template <template <typename> class A1  = DummyAccessor,
          template <typename> class A2  = DummyAccessor,
          template <typename> class A3  = DummyAccessor,
          template <typename> class A4  = DummyAccessor,
          template <typename> class A5  = DummyAccessor,
          template <typename> class A6  = DummyAccessor,
          template <typename> class A7  = DummyAccessor,
          template <typename> class A8  = DummyAccessor,
          template <typename> class A9  = DummyAccessor,
          template <typename> class A10 = DummyAccessor,
          template <typename> class A11 = DummyAccessor,
          template <typename> class A12 = DummyAccessor,
          template <typename> class A13 = DummyAccessor,
          template <typename> class A14 = DummyAccessor,
          template <typename> class A15 = DummyAccessor>

class EntryMaker : public A1<A2<A3<A4<A5<A6<A7<A8<A9<A10<A11<A12<A13<A14<A15<NullAccessor>
                 > > > > > > > > > > > > > >
{
    typedef A1<A2<A3<A4<A5<A6<A7<A8<A9<A10<A11<A12<A13<A14<A15<NullAccessor>
            > > > > > > > > > > > > > > Base ;
public:
    //! Creates a new entry object initialized by given @p metaData.
    EntryMaker(const odb::MetaData& metaData)
      : Base(metaData),
        data_(0)
    {}

    //! Destroys entry object.
    ~EntryMaker()
    {}

    //! Assigns @p other entry to the current one.
    EntryMaker& operator=(const EntryMaker& other)
    {
        if (this == &other)
            return *this;

        static_cast<Base*>(this)->copy(static_cast<const Base&>(other));
        data_ = other.data_;

        return *this;
    }

    //! Wraps given @p data array.
    void wrap(double* data)
    {
        static_cast<Base*>(this)->wrap(data);
        data_ = data;
    }

    //! Returns underlying data array wrapped by the entry.
    double* data() { return data_; }

    //! Returns underlying data array wrapped by the entry.
    const double* data() const { return data_; }

private:
    double* data_;
};

template <typename Accessor, typename DerivedProxyAccessor,
         typename NextProxyAccessor>
class ProxyAccessor : public NextProxyAccessor
{
public:
    ProxyAccessor(const odb::MetaData& metaData)
        : NextProxyAccessor(metaData),
          accessor_(metaData.columnIndex(DerivedProxyAccessor::columnName()), DerivedProxyAccessor::columnName()) {}

    virtual ~ProxyAccessor() {}

    void copy(const DerivedProxyAccessor& other)
    {
        accessor_.copy(other.accessor_);
        static_cast<NextProxyAccessor*>(this)->copy(static_cast<const NextProxyAccessor&>(other));
    }

    void wrap(double* data)
    {
        accessor_.wrap(data);
        static_cast<NextProxyAccessor*>(this)->wrap(data);
    }

protected:
    Accessor accessor_;
};

#define MAKE_ACCESSOR(TYPE, NAME, METHOD, COLUMN) \
template <typename NextAccessor> \
class NAME : public ProxyAccessor<TYPE##Accessor, \
                            NAME<NextAccessor>, NextAccessor> \
{ \
public: \
    NAME(const odb::MetaData& metaData) \
        : ProxyAccessor<TYPE##Accessor, NAME<NextAccessor>, \
          NextAccessor>(metaData) {} \
 \
    virtual ~NAME() {} \
 \
    TYPE##Accessor& METHOD() { return this->accessor_; } \
 \
    const TYPE##Accessor& METHOD() const { return this->accessor_; } \
 \
    static const char* columnName() { return COLUMN; } \
};

#define MAKE_VALUE_ACCESSOR(CLASS_NAME, METHOD_NAME, COLUMN_NAME) \
        MAKE_ACCESSOR(Value, CLASS_NAME, METHOD_NAME, COLUMN_NAME)

#define MAKE_CODE_ACCESSOR(CLASS_NAME, METHOD_NAME, COLUMN_NAME) \
        MAKE_ACCESSOR(Code, CLASS_NAME, METHOD_NAME, COLUMN_NAME)

#define MAKE_BITFIELD_ACCESSOR(CLASS_NAME, METHOD_NAME, COLUMN_NAME) \
        MAKE_ACCESSOR(Bitfield, CLASS_NAME, METHOD_NAME, COLUMN_NAME)

#define MAKE_STRING_ACCESSOR(CLASS_NAME, METHOD_NAME, COLUMN_NAME) \
        MAKE_ACCESSOR(String, CLASS_NAME, METHOD_NAME, COLUMN_NAME)

MAKE_VALUE_ACCESSOR(LatitudeAccessor, latitude, "lat");
MAKE_VALUE_ACCESSOR(LongitudeAccessor, longitude, "lon");
MAKE_VALUE_ACCESSOR(DateAccessor, date, "date");
MAKE_VALUE_ACCESSOR(TimeAccessor, time, "time");
MAKE_VALUE_ACCESSOR(SequenceNoAccessor, sequenceNo, "seqno");
MAKE_VALUE_ACCESSOR(PrescribedErrorAccessor, prescribedError, "obs_error");
MAKE_VALUE_ACCESSOR(PersistenceErrorAccessor, persistenceError, "pers_error");
MAKE_VALUE_ACCESSOR(FinalErrorAccessor, finalError, "final_obs_error");
MAKE_VALUE_ACCESSOR(FirstGuessErrorAccessor, firstGuessError, "fg_error");
MAKE_VALUE_ACCESSOR(VerticalCoordinateAccessor, verticalCoordinate, "vertco_reference_1");
MAKE_VALUE_ACCESSOR(ObsValueAccessor, obsValue, "obsvalue");
MAKE_VALUE_ACCESSOR(BiasCorrectionAccessor, biasCorrection, "biascorr");
MAKE_VALUE_ACCESSOR(AnemometerHeightAccessor, anemometerHeight, "anemoht");
MAKE_VALUE_ACCESSOR(BarometerHeightAccessor, barometerHeight, "baroht");
MAKE_VALUE_ACCESSOR(StationAltitudeAccessor, stationAltitude, "stalt");
MAKE_VALUE_ACCESSOR(DatumQcFlagAccessor, datumQcFlag, "datum_qcflag");
MAKE_VALUE_ACCESSOR(AnalysisDepartureAccessor, analysisDeparture, "an_depar");
MAKE_VALUE_ACCESSOR(FirstGuessDepartureAccessor, firstGuessDeparture, "fg_depar");

MAKE_CODE_ACCESSOR(InstrumentTypeAccessor, instrumentType, "instrument_type@hdr");
MAKE_CODE_ACCESSOR(InstrumentTypeAtHdrAccessor, instrumentTypeAtHdr, "instrument_type@hdr");
MAKE_CODE_ACCESSOR(InstrumentTypeAtResatAccessor, instrumentTypeAtResat, "instrument_type@resat");
MAKE_CODE_ACCESSOR(SensorAccessor, sensor, "sensor");
MAKE_CODE_ACCESSOR(VarNoAccessor, varNo, "varno");
MAKE_CODE_ACCESSOR(ObsGroupAccessor, obsGroup, "groupid");
MAKE_CODE_ACCESSOR(ObsTypeAccessor, obsType, "obstype");
MAKE_CODE_ACCESSOR(CodeTypeAccessor, codeType, "codetype");
MAKE_CODE_ACCESSOR(ReportTypeAccessor, reportType, "reportype");
MAKE_CODE_ACCESSOR(VerticalCoordinateTypeAccessor, verticalCoordinateType, "vertco_type");
MAKE_CODE_ACCESSOR(PressureCodeAccessor, pressureCode, "ppcode");
MAKE_CODE_ACCESSOR(StationTypeAccessor, stationType, "station_type");
MAKE_CODE_ACCESSOR(SatelliteIdentifierAccessor, satelliteIdentifier, "satellite_identifier@sat");

MAKE_BITFIELD_ACCESSOR(ReportStatusAccessor, reportStatus, "report_status");
MAKE_BITFIELD_ACCESSOR(ReportEvent1Accessor, reportEvent1, "report_event1");
MAKE_BITFIELD_ACCESSOR(ReportEvent2Accessor, reportEvent2, "report_event2");
MAKE_BITFIELD_ACCESSOR(ReportRdbFlagAccessor, reportRdbFlag, "report_rdbflag");
MAKE_BITFIELD_ACCESSOR(DatumStatusAccessor, datumStatus, "datum_status");
MAKE_BITFIELD_ACCESSOR(DatumRdbFlagAccessor, datumRdbFlag, "datum_rdbflag");
MAKE_BITFIELD_ACCESSOR(DatumEvent1Accessor, datumEvent1, "datum_event1");
MAKE_BITFIELD_ACCESSOR(DatumEvent2Accessor, datumEvent2, "datum_event2");
MAKE_BITFIELD_ACCESSOR(LevelAccessor, level, "level");

MAKE_STRING_ACCESSOR(StationIdAccessor, stationId, "statid");

} // namespace cope

#endif // cope_utils_Accessors_H
