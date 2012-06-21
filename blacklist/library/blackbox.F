      SUBROUTINE blackbox(
     $     KOUT, KATEGORY, KPRINT,
     $     KTEST_MDI,
     $     KCMBLI, ZCMCCC,
     $     KFEEDBACK, KFEEDBACK_SIZE,
     $     ZDATA, KDATA)

      implicit none
      integer, intent(in)  :: KOUT, KATEGORY, KPRINT, KTEST_MDI
      integer, intent(out) :: KCMBLI
      real,    intent(out) :: ZCMCCC
      integer, intent(in)  :: KFEEDBACK_SIZE, KDATA
      integer, intent(out) :: KFEEDBACK(0:KFEEDBACK_SIZE-1)
      real, intent(in)     :: ZDATA(KDATA)
! === END OF INTERFACE BLOCK ===

c--   NAME_INDEX-definition
#include "yomblackbox.h"

c     
c     Call the C-interface layer of the BLACKLIST condition stuff
c

      CALL blacklist(
     $     KATEGORY, KPRINT,
     $     KTEST_MDI,
     $     KCMBLI, ZCMCCC,
     $     KFEEDBACK, KFEEDBACK_SIZE,
     $     NAME_INDEX(0), NAME_INDEX_LEN,
     $     ZDATA(1), KDATA)

      END SUBROUTINE blackbox
