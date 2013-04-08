/// @file   Whitelist.cc
/// @author Tomas Kral, ECMWF, 2011

#include "cope/utils/Whitelist.h"

#include "Resource.h"
#include "TextReader.h"

namespace cope {

Whitelist::Whitelist()
  : VarNoLookupTable<CodeTypeLookupTable<bool> >(false)
{
    loadFromFile(Resource<std::string>("$COPE_WHITELIST", ""));
}

void Whitelist::loadFromFile(const std::string& fileName)
{
    odb::TextReader reader(fileName);
    odb::TextReader::iterator it = reader.begin();
    Entry entry(it->columns());

    for (; it != reader.end(); ++it)
    {
        entry.wrap(const_cast<double*>(it->data()));

        bool isCodeTypeMissing = (entry.codeType() == odb::MISSING_VALUE_INT);
        bool isVariableMissing = (entry.varNo() == odb::MISSING_VALUE_INT);

        if (!isCodeTypeMissing && !isVariableMissing)
        {
            /// @todo Check that parsed codetype and varno are valid.
            /// We need to wait for final CodeTable's interface to
            /// do this in elegant way. 

            (*this)[entry.varNo()][entry.codeType()] = true;
        }
    }
}

} // namespace cope
