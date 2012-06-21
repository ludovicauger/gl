      SUBROUTINE CONRCD2C(CDDR,PDDR,KDDR)

!**** SUBROUTINE CONRCD2C - COVERT REAL PART OF CMA DDR TO
!                           CHARACTER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        REAL PART OF CMA DDR CONVERSION INTO CHARACTER

!**   INTERFACE
!     ---------

!        CALL CONRCD2I(CDDR,PDDR,KDDR)
!     WHERE:
!           CDDR   = DDR TYPE
!           PDDR   = DDR ARRAY
!           KDDR   = DDR ARRAY

!        CONRCMDI IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE CONVERSION.

!     EXTERNALS
!     ---------

!        CHAR2INT - STORE CHARACTER INTO INTEGER
!        RTOC     - REAL TO CHARACTER CONVERSION

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXDCL
      USE YOMCMDDR , ONLY : NCD1IL   ,NCD1LFS  ,NCD1LSS  ,NCD2IL   ,
     &            NCD2LFS  ,NCD2LSS
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDDR

!-----------------------------------------------------------------------

      REAL
     & PDDR    (NMXDCL  )

!-----------------------------------------------------------------------

      INTEGER
     & KDDR    (NMXDCL  )
!*
!-----------------------------------------------------------------------

!        1.             CONVERT CHARACTER PART OF CMA DDR INTO REAL
!                       -------------------------------------------


!*          1.1         CHARACTER SECTION


!*          1.1.1       FIND OUT POS./LEN.

      INOS2CHA = 0
      IPOSC    = 0
      IPOSR    = 0
      IF(CDDR.EQ.'DDR 1')                THEN
        INOS2CHA = KDDR   (NCD1LSS )
        IPOSC    = KDDR   (NCD1IL  ) + KDDR(NCD1LFS) + 1
        IPOSR    = KDDR   (NCD1IL  ) + KDDR(NCD1LFS) + 1
      ELSEIF(CDDR.EQ.'DDR 2')           THEN
        INOS2CHA = KDDR   (NCD2LSS )
        IPOSC    = KDDR   (NCD2IL  ) + KDDR(NCD2LFS) + 1
        IPOSR    = KDDR   (NCD2IL  ) + KDDR(NCD2LFS) + 1
      ELSE
        WRITE (NOUT,'(''0ERROR IN CONCCD2R'')')
        WRITE (NOUT,'('' UNKNOWN DDR TYPE: '',A)') CDDR
        CALL ENDRUN
      ENDIF

!*          1.1.2       CONVERT IT

      DO JL8 = 0 , INOS2CHA-1 , 8
        IAPOSI = IPOSC + JL8
        IAPOSR = IPOSR + JL8
        CALL RTOC(PDDR   (IAPOSR),CL,8)
        CALL CHAR2INT(CL,KDDR   (IAPOSI),1,8,8)
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CONRCD2C
