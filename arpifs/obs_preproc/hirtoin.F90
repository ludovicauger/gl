SUBROUTINE HIRTOIN()
implicit none
INTERFACE
#include "abortdb.h"
END INTERFACE
CALL ABORTDB('HIRTOIN','This routine is now obsolete',-1)
END SUBROUTINE HIRTOIN
