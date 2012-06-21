SUBROUTINE RDRADCOEF (KSTA,KEND,KJUMP,KPCT,&
                     &KFIELDSS,KFIELDST,&
                     &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
                     &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
                     &PRAT4C,PRAT4N,PRAT5C,PRAT5N,PCOR,PAC)


!**** *RDRADCOF* - Read out the constants for solar and thermal radiation

!     Purpose.  Read out the constants for solar and thermal radiation
!     --------  (grid-point transmission coefficients) from work file:
!               they are used in the simplified physics.

!**   Interface.
!     ----------
!        *CALL* *RDRADCOEF(...)*

!        Explicit arguments :  KPCT     - packet number         (input)
!        --------------------  KSTA     - start adress         (input)
!                              KEND     - end adress           (input)
!                              KJUMP    - offset into gp array (input)
!                              KFIELDSS - number of fields     (input)
!                              KFIELDST (currently useless)
!                              PRAB3C to PAC: transmission coefficients (output)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. EMPTB - interface to packing routines
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Janiskova

!     Modifications.
!     --------------
!        Original : 99-02-09
!        Modified :

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMRCOEF , ONLY : LGLOBRAD &
                    &, NLENGSRB ,SOLRAD &
                    &, NLENGTRB ,THERRAD &
                    &, NPCKFSR  ,NEXPBSR &
                    &, NPCKFTHR ,NEXPBTHR &
                    &, NLATWR   ,NLATRD

!     ------------------------------------------------------------------

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN) :: KEND
INTEGER_M,INTENT(IN) :: KFIELDSS
INTEGER_M,INTENT(IN) :: KFIELDST
INTEGER_M,INTENT(IN) :: KJUMP
INTEGER_M,INTENT(IN) :: KPCT
INTEGER_M,INTENT(IN) :: KSTA

! * OUTPUT:
REAL_B,INTENT(OUT) :: PRAB3C(NPROMA,NFLEVG),PRAB3N(NPROMA,NFLEVG)&
    &,PRAB4C(NPROMA,NFLEVG),PRAB4N(NPROMA,NFLEVG)&
    &,PRAB6C(NPROMA,NFLEVG),PRAB6N(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PRAT1C(NPROMA,NFLEVG),PRAT1N(NPROMA,NFLEVG)&
    &,PRAT2C(NPROMA,NFLEVG),PRAT2N(NPROMA,NFLEVG)&
    &,PRAT3C(NPROMA,NFLEVG),PRAT3N(NPROMA,NFLEVG)&
    &,PRAT4C(NPROMA,NFLEVG),PRAT4N(NPROMA,NFLEVG)&
    &,PRAT5C(NPROMA,NFLEVG),PRAT5N(NPROMA,NFLEVG)&
    &,PCOR  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PAC(NFLEVG+1,NFLEVG+1)


! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBLOCKSS, IJUMP, ILENBS, ILENBT, IPCKUNITS, ISTAGPSB, &
             &ISTAGPTB, IWORDS, IWORDT, JF


INTERFACE
#include "emptb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ OUT GRIDPOINT ARRAY.
!              --------------------------

NLATRD=NLATRD+1

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1
IWORDT = NFLEVG+1

!*       1.2       READ OUT BUFFER

ILENBS   = NLENGSRB
ILENBT   = (NFLEVG+1)*(NFLEVG+1)

IJUMP=KJUMP-1

IF (NPCKFSR == 1) THEN
  ISTAGPSB = 1+IJUMP*KFIELDSS
ELSE
  IBLOCKSS=IJUMP/NPROMA
  IF (IBLOCKSS*NPROMA /= IJUMP)&
   &CALL ABOR1('SOLRAD: INCONSISTENT WRITING OF PACKED DATA')
  IPCKUNITS = (NPROMA+NPCKFSR-1)/NPCKFSR
  ISTAGPSB = 1+IPCKUNITS*IBLOCKSS*KFIELDSS
ENDIF

IF (NPCKFTHR == 1) THEN
  ISTAGPTB = 1
ELSE
  CALL ABOR1('THERRAD: NPCKFTHR CANNOT BE DIFFERENT THAN 1')
ENDIF


!        1.3      SOLAR RADIATION COEFFICIENTS, CORRECTION FACTOR
!                 FOR THERMAL RADIATION AND MATRIX OF THERMAL
!                 RADIATION COEFFICIENTS

  DO JF=1,NFLEVG
    CALL EMPTB(IWORDS,PRAB3C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAB3N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAB4C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAB4N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAB6C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAB6N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)

    CALL EMPTB(IWORDS,PRAT1C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAT1N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAT2C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAT2N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAT3C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAT3N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAT4C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAT4N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAT5C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL EMPTB(IWORDS,PRAT5N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)

    CALL EMPTB(IWORDS,PCOR(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
  ENDDO

  IF (LGLOBRAD) THEN
    DO JF=1,NFLEVG+1
      CALL EMPTB(IWORDT,PAC(1,JF),THERRAD(1,:)&
       &,ILENBT,ISTAGPTB,NPCKFTHR,NEXPBTHR)
    ENDDO
  ELSE
    DO JF=1,NFLEVG+1
      CALL EMPTB(IWORDT,PAC(1,JF),THERRAD(NLATRD,:)&
       &,ILENBT,ISTAGPTB,NPCKFTHR,NEXPBTHR)
    ENDDO
  ENDIF



!       1.4  UPDATE FOR LATITUDE

IF (NLATRD == NLATWR) THEN
  NLATRD=0
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RDRADCOEF


