SUBROUTINE WRRADCOEF (KSTA,KEND,KJUMP,KPCT,&
                     &KFIELDSS,KFIELDST,&
                     &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
                     &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
                     &PRAT4C,PRAT4N,PRAT5C,PRAT5N,PCOR,PAC)


!**** *WRRADCOF* - Write out the constants for solar and thermal radiation

!     Purpose.  Write out the constants for solar and thermal radiation
!     --------  (grid-point transmission coefficients) from work file.

!**   Interface.
!     ----------
!        *CALL* *WRRADCOEF(...)*

!        Explicit arguments :  KPCT     - packet number         (input)
!        --------------------  KSTA     - start adress         (input)
!                              KEND     - end adress           (input)
!                              KJUMP    - offset into gp array (input)
!                              KFIELDSS - number of fields     (input)
!                              KFIELDST (currently useless)
!                              PRAB3C to PAC: grid-point transmission
!                                       coefficients to be written
!                                       (inout for PAC; input for other ones)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. FILLB    - interface to packing routines
!     ---------- MIOWRITE - write routine from MIO package

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Janiskova

!     Modifications.
!     --------------
!        Original : 99-02-05
!        Modified :

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMRCOEF , ONLY : LGLOBRAD &
                    &, NLENGSRB ,SOLRAD &
                    &, NLENGTRB ,THERRAD &
                    &, NPCKFSR  ,NEXPBSR &
                    &, NPCKFTHR ,NEXPBTHR &
                    &, NLATWR   ,TRWEIGHT ,TRMATSUM

!     ------------------------------------------------------------------

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN) :: KEND
INTEGER_M,INTENT(IN) :: KFIELDSS
INTEGER_M,INTENT(IN) :: KFIELDST
INTEGER_M,INTENT(IN) :: KJUMP
INTEGER_M,INTENT(IN) :: KPCT
INTEGER_M,INTENT(IN) :: KSTA
REAL_B,INTENT(IN) :: PRAB3C(NPROMA,NFLEVG),PRAB3N(NPROMA,NFLEVG)&
    &,PRAB4C(NPROMA,NFLEVG),PRAB4N(NPROMA,NFLEVG)&
    &,PRAB6C(NPROMA,NFLEVG),PRAB6N(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PRAT1C(NPROMA,NFLEVG),PRAT1N(NPROMA,NFLEVG)&
    &,PRAT2C(NPROMA,NFLEVG),PRAT2N(NPROMA,NFLEVG)&
    &,PRAT3C(NPROMA,NFLEVG),PRAT3N(NPROMA,NFLEVG)&
    &,PRAT4C(NPROMA,NFLEVG),PRAT4N(NPROMA,NFLEVG)&
    &,PRAT5C(NPROMA,NFLEVG),PRAT5N(NPROMA,NFLEVG)&
    &,PCOR  (NPROMA,NFLEVG)
! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PAC(NFLEVG+1,NFLEVG+1)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBLOCKSS, IJUMP, ILENBS, ILENBT, IPCKUNITS, ISTAGPSB, &
             &ISTAGPTB, IWORDS, IWORDT, JF, JJ, JK

INTERFACE
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

NLATWR=NLATWR+1

!*       1.1       CALCULATE LENGTHS

IWORDS = KEND-KSTA+1
IWORDT = NFLEVG+1

!*       1.2       WRITE OUT BUFFER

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
    CALL FILLB(IWORDS,PRAB3C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAB3N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAB4C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAB4N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAB6C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAB6N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)

    CALL FILLB(IWORDS,PRAT1C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAT1N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAT2C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAT2N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAT3C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAT3N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAT4C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAT4N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAT5C(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
    CALL FILLB(IWORDS,PRAT5N(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)

    CALL FILLB(IWORDS,PCOR(KSTA,JF),SOLRAD(:)&
     &,ILENBS,ISTAGPSB,NPCKFSR,NEXPBSR)
  ENDDO

  IF (LGLOBRAD) THEN
    IF (NLATWR == NLENGTRB) THEN
      DO JJ=1,NFLEVG+1
        DO JK=1,NFLEVG+1
          PAC(JJ,JK)=TRMATSUM(JJ,JK)/TRWEIGHT(JJ,JK)
        ENDDO
      ENDDO
      DO JF=1,NFLEVG+1
        CALL FILLB(IWORDT,PAC(1,JF),THERRAD(1,:)&
         &,ILENBT,ISTAGPTB,NPCKFTHR,NEXPBTHR)
      ENDDO
    ENDIF
  ELSE
    DO JF=1,NFLEVG+1
      CALL FILLB(IWORDT,PAC(1,JF),THERRAD(NLATWR,:)&
       &,ILENBT,ISTAGPTB,NPCKFTHR,NEXPBTHR)
    ENDDO
  ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRRADCOEF


