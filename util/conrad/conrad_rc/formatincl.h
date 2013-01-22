// Add following three lines for your format replacing SIMPLEF with your format's name used in format/Read(your format name).cpp.h file and SimpleFormat with your format's name.
#ifdef FORMAT_SIMPLEF
#include "format/ReadSimpleFormat.cpp.h"
#endif
#ifdef FORMAT_IRISRAW
#include "format/ReadIRISRAW.cpp.h"
#endif
#ifdef FORMAT_ZAMG
#include "format/ReadZAMG.cpp.h"
#endif
