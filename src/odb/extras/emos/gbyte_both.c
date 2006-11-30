/* gbyte_both.c */

#if defined(LITTLE) || defined(LITTLE_ENDIAN)
/* Little endian machines */

#include "gbyte_alpha.h"

#else
/* Big endian machines */

#include "gbyte.h"

#endif
