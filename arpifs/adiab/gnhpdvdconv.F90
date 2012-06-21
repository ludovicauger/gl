SUBROUTINE GNHPDVDCONV( &
  & PSPSP,          &! 01: surface pressure
  & PSPT,           &! 02: temperature
  & PSPSPD,         &! 03: NH pressure departure
  & PSPSVD,         &! 04: NH vertical divergence
  & LDMODEL_TO_FILE &! 05: switch for model to file / file to model
                     !     conversion
& )

#include "tsmbkind.h"

USE YOMCST   , ONLY : RD
USE YOMCT0   , ONLY : LNHDYN ,LELAM
USE YOMDIM   , ONLY : NFLEVG ,NFLSUR ,NSPEC2 ,NPROMA ,LSPT
USE YOMDYN   , ONLY : SITR   ,SITLAF ,SILNPR ,NPDVAR ,NVDVAR
USE YOMGEM   , ONLY : VAH    ,VBH    ,VC     ,VDELB  ,NGPTOT
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!* GNHPDVDCONV - Conversion of NH variables (model to file and vice-versa)

!     Purpose.
!     --------
!        To convert NH pressure departure and pseudovertical divergence
!        between model and file. Variables are scaled in model,
!        unscaled in file.

!     Explicit arguments :
!     --------------------
!        See interface

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        P. Smolikova, J. Masek

!     Modifications.
!     --------------
!        Original : 2001-06-25
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! INPUT ARGUMENTS
REAL_B, INTENT(IN)    :: PSPSP        (NSPEC2)
REAL_B, INTENT(IN)    :: PSPT  (NFLSUR,NSPEC2)
REAL_B, INTENT(INOUT) :: PSPSPD(NFLSUR,NSPEC2)
REAL_B, INTENT(INOUT) :: PSPSVD(NFLSUR,NSPEC2)

LOGICAL, INTENT(IN) :: LDMODEL_TO_FILE

! LOCAL INTEGER SCALARS
INTEGER_M :: JLEV
INTEGER_M :: IST,IEND,IPROMA

! LOCAL REAL ARRAYS
REAL_B :: ZSPEC (NFLSUR,NSPEC2)
REAL_B :: ZSPEC2       (NSPEC2)

REAL_B :: ZSP(NGPTOT)
REAL_B :: ZT (NGPTOT,NFLEVG)
REAL_B :: ZPD(NGPTOT,NFLEVG)
REAL_B :: ZVD(NGPTOT,NFLEVG)

REAL_B :: ZDELP (NPROMA,  NFLEVG)
REAL_B :: ZRDELP(NPROMA,  NFLEVG)
REAL_B :: ZLNPR (NPROMA,  NFLEVG)
REAL_B :: ZALPH (NPROMA,  NFLEVG)
REAL_B :: ZRTGR (NPROMA,  NFLEVG)
REAL_B :: ZRPRE (NPROMA,  NFLEVG)
REAL_B :: ZRPP  (NPROMA,  NFLEVG)
REAL_B :: ZPREH (NPROMA,0:NFLEVG)
REAL_B :: ZPREF (NPROMA,  NFLEVG)

!------------------------------------------------------------------

!*   1. CHECK CONSISTENCY
!       -----------------

IF ( .NOT.LNHDYN ) THEN
  WRITE(NULOUT,*) 'LNHDYN=.F. => GNHPDVDCONV SHOULD NOT BE CALLED!'
  CALL ABOR1('GNHPDVDCONV: ABOR1 CALLED!')
ELSEIF ( .NOT.LSPT .AND. NVDVAR > 0 ) THEN
  WRITE(NULOUT,*) 'LSPT=.F., NVDVAR > 0 => CANNOT TRANSFORM NH VARIABLES!'
  CALL ABOR1('GNHPDVDCONV: ABOR1 CALLED!')
ENDIF

!*   2. TRANSFORM SPECTRAL FIELDS TO GRID POINT SPACE
!       ---------------------------------------------

IF ( NVDVAR > 0 ) THEN

  ! temperature
  ZSPEC(:,:)=PSPT(:,:)  ! copy to avoid overwriting of input argument
  IF ( LELAM ) THEN
    CALL ESPEREE(NFLSUR,NFLEVG,ZSPEC,ZT)
  ELSE
    CALL SPEREE(NFLSUR,NFLEVG,ZSPEC,ZT)
  ENDIF

ENDIF

! NH pressure departure
IF ( LELAM ) THEN
  CALL ESPEREE(NFLSUR,NFLEVG,PSPSPD,ZPD)
ELSE
  CALL SPEREE(NFLSUR,NFLEVG,PSPSPD,ZPD)
ENDIF

! pseudo vertical divergence
IF ( LELAM ) THEN
  CALL ESPEREE(NFLSUR,NFLEVG,PSPSVD,ZVD)
ELSE
  CALL SPEREE(NFLSUR,NFLEVG,PSPSVD,ZVD)
ENDIF

IF ( NPDVAR > 0 .OR. NVDVAR > 1 ) THEN

  ! surface pressure
  ZSPEC2(:)=PSPSP(:)  ! copy to avoid overwriting of input argument
  IF ( LELAM ) THEN
    CALL ESPEREE(1,1,ZSPEC2,ZSP)
  ELSE
    CALL SPEREE(1,1,ZSPEC2,ZSP)
  ENDIF

ENDIF

!*   3. GRID POINT COMPUTATIONS
!       -----------------------

! loop through sections of length NPROMA
DO IST = 1,NGPTOT,NPROMA

  IEND   = MIN(IST+NPROMA-1,NGPTOT)  ! last element
  IPROMA = IEND-IST+1                ! actual number of elements

  !*   3.1 COMPUTE PRESSURES

  IF ( NPDVAR > 0 .OR. NVDVAR > 1 ) THEN
 
    ZPREH(1:IPROMA,NFLEVG)=EXP(ZSP(IST:IEND))

    CALL GPPREH(IPROMA,1,IPROMA,NFLEVG,VAH,VBH,ZPREH(1:IPROMA,:))
    CALL GPXYB(IPROMA,1,IPROMA,NFLEVG,VDELB,VC, &
    & ZPREH(1:IPROMA,:),ZDELP(1:IPROMA,:),ZRDELP(1:IPROMA,:), &
    & ZLNPR(1:IPROMA,:),ZALPH(1:IPROMA,:),ZRTGR (1:IPROMA,:), &
    & ZRPRE(1:IPROMA,:),ZRPP (1:IPROMA,:))
    CALL GPPREF(IPROMA,1,IPROMA,NFLEVG,VAH,VBH, &
    & ZALPH(1:IPROMA,:),ZPREH(1:IPROMA,:),ZPREF(1:IPROMA,:))

  ENDIF

  IF ( LDMODEL_TO_FILE ) THEN

    !*   3.2 TRANSFORM FROM MODEL TO FILE

    DO JLEV = 1,NFLEVG

      ! transform NH pressure departure
      IF ( NPDVAR == 0 ) THEN
        ZPD(IST:IEND,JLEV) = ZPD(IST:IEND,JLEV)*SITLAF(JLEV)
      ELSEIF ( NPDVAR == 1 ) THEN
        ZPD(IST:IEND,JLEV) = ZPD(IST:IEND,JLEV)*ZPREF(1:IPROMA,JLEV)
      ELSEIF ( NPDVAR == 2 ) THEN
        ZPD(IST:IEND,JLEV) = ( EXP(ZPD(IST:IEND,JLEV))-_ONE_ )* &
        & ZPREF(1:IPROMA,JLEV)
      ENDIF

      ! transform vertical divergence
      IF ( NVDVAR == 0 ) THEN
        ZVD(IST:IEND,JLEV) = RD*SITR* &
        & SILNPR(JLEV)*ZVD(IST:IEND,JLEV)
      ELSEIF ( NVDVAR == 1 ) THEN
        ZVD(IST:IEND,JLEV) = RD*ZT(IST:IEND,JLEV)* &
        & SILNPR(JLEV)*ZVD(IST:IEND,JLEV)
      ELSEIF ( NVDVAR == 2 ) THEN
        ZVD(IST:IEND,JLEV) = RD*ZT(IST:IEND,JLEV)* &
        & ZLNPR(1:IPROMA,JLEV)*ZVD(IST:IEND,JLEV)
      ELSEIF ( NVDVAR == 3 ) THEN
        ZVD(IST:IEND,JLEV) = RD*ZT(IST:IEND,JLEV)* &
        & ZLNPR(1:IPROMA,JLEV)*ZVD(IST:IEND,JLEV)/ &
        & ( ZPD(IST:IEND,JLEV)/ZPREF(1:IPROMA,JLEV)+_ONE_ )
      ENDIF

    ENDDO  ! JLEV = 1,NFLEVG

  ELSE

    !*   3.3 TRANSFORM FROM FILE TO MODEL

    DO JLEV = 1,NFLEVG

      ! transform vertical divergence
      IF ( NVDVAR == 0 ) THEN
        ZVD(IST:IEND,JLEV) = ZVD(IST:IEND,JLEV)/ &
        & ( RD*SITR*SILNPR(JLEV) )
      ELSEIF ( NVDVAR == 1 ) THEN
        ZVD(IST:IEND,JLEV) = ZVD(IST:IEND,JLEV)/ &
        & ( RD*ZT(IST:IEND,JLEV)*SILNPR(JLEV) )
      ELSEIF ( NVDVAR == 2 ) THEN
        ZVD(IST:IEND,JLEV) = ZVD(IST:IEND,JLEV)/ &
        & ( RD*ZT(IST:IEND,JLEV)*ZLNPR(1:IPROMA,JLEV) )
      ELSEIF ( NVDVAR == 3 ) THEN
        ZVD(IST:IEND,JLEV) = ZVD(IST:IEND,JLEV)/ &
        & ( RD*ZT(IST:IEND,JLEV)*ZLNPR(1:IPROMA,JLEV) )* &
        & ( ZPD(IST:IEND,JLEV)/ZPREF(1:IPROMA,JLEV)+_ONE_ )
      ENDIF

      ! transform NH pressure departure
      IF ( NPDVAR == 0 ) THEN
        ZPD(IST:IEND,JLEV) = ZPD(IST:IEND,JLEV)/SITLAF(JLEV)
      ELSEIF ( NPDVAR == 1 ) THEN
        ZPD(IST:IEND,JLEV) = ZPD(IST:IEND,JLEV)/ZPREF(1:IPROMA,JLEV)
      ELSEIF ( NPDVAR == 2 ) THEN
        ZPD(IST:IEND,JLEV) = &
        & LOG( ZPD(IST:IEND,JLEV)/ZPREF(1:IPROMA,JLEV)+_ONE_ )
      ENDIF

    ENDDO  ! JLEV = 1,NFLEVG

  ENDIF

ENDDO  ! IST = 1,NGPTOT,NPROMA

!*   4. TRANSFORM NH FIELDS BACK TO SPECTRAL SPACE
!       ------------------------------------------

IF ( LELAM ) THEN
  CALL EREESPE(NFLSUR,NFLEVG,PSPSPD,ZPD)
  CALL EREESPE(NFLSUR,NFLEVG,PSPSVD,ZVD)
ELSE
  CALL REESPE(NFLSUR,NFLEVG,PSPSPD,ZPD)
  CALL REESPE(NFLSUR,NFLEVG,PSPSVD,ZVD)
ENDIF

!------------------------------------------------------------------

RETURN
END SUBROUTINE GNHPDVDCONV
