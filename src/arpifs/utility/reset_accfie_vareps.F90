SUBROUTINE RESET_ACCFIE_VAREPS(KSTEP)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RDAY     ,REA      ,REPSM    ,&
 & RV       ,RCPV     ,RETV     ,&
 & RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,&
 & RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,&
 & RGAMS    ,RALPD    ,RBETD    ,RGAMD   ,RG
USE YOMDPHY  , ONLY : NGP      ,NVDIAG   
USE YOMVAREPS, ONLY : NST_FCLENGTH_INI, NAFVAREPS, NAFVAREPSGC
USE YOMGRB   , ONLY : NLEG,       &
 & NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,&
 & NGRBCP   ,NGRBSF   ,NGRBSDOR ,NGRBSWL2 ,NGRBSR   ,&
 & NGRBE    ,NGRBSWL3 ,NGRBSRC  ,NGRBRO   ,NGRBSWL4 ,&
 & NGRBCSF  ,NGRBLSF  ,NGRBFSR
USE YOMGEM   , ONLY : NGPTOT
USE YOMPHYDS , ONLY : NVDIAGGB
USE YOMGPPB  , ONLY : GPPBUF
USE PTRGPD   , ONLY : MVDIAG

#ifdef DOC

!**** *RESET_ACCFIE_VAREPS*  - UPDATE TIME OF THE MODEL

!     Purpose.
!     --------
!     UPDATE TIME OF THE MODEL

!**   Interface.
!     ----------
!        *CALL* *RESET_ACCFIE_VAREPS(KSTEP)

!        Explicit arguments :
!        --------------------
!        KSTEP   : TIME STEP INDEX

!        Implicit arguments :
!        --------------------
!        YOMRIP

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Roberto Buizza *ECMWF*

!     Modifications.
!     --------------
!        Original : 24 June 2005

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM) :: IFILE, JL, IFIELDS, JSTGLO, IEND, IPCT, IST, IFLDP, JV
LOGICAL            :: LLDINOR , LLDSPOR
REAL(KIND=JPRB) :: ZFIELD(NGPTOT,NGP)
REAL(KIND=JPRB) :: ZGPP(NPROMA,NGP)
REAL(KIND=JPRB) :: ZD1, ZD2, ZD3, ZD4, ZSCALE, ZSCALER
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM), EXTERNAL :: ISRCHEQ

!     ------------------------------------------------------------------

#include "gpnorm2.intfb.h"
#include "sc2wrg.intfb.h"
#include "sc2rdg.intfb.h"
#include "sugridg.intfb.h"

#include "fctast.h"
#include "fcttim.h"
#include "fcttrm.h"

IF (LHOOK) CALL DR_HOOK('RESET_ACCFIE_VAREPS',0,ZHOOK_HANDLE)

!        Update accumulated fields for VAREPS

IF( (NLEG >= 2) .AND. (KSTEP == NST_FCLENGTH_INI) ) THEN
  WRITE(NULOUT,'(A,1X,I10)') ' VAREPS accumulated fields - UPDATE KSTEP=',KSTEP
  WRITE(NULOUT,'(A,1X,I10)') ' >> VAREPS accumulated fields - KSTEP=',KSTEP
  WRITE(NULOUT,'(A,1X,I10)') ' >> ......................... - NST_FCLENGTH_INI=',NST_FCLENGTH_INI
  WRITE(NULOUT,'(A,1X,I10)') ' >> ......................... - NLEG=',NLEG
  WRITE(NULOUT,'(A,1X,I10)') ' >> ......................... - NVDIAG=',NVDIAG
  WRITE(NULOUT,'(A,1X,I10)') ' >> ......................... - MVDIAG=',MVDIAG
  WRITE(NULOUT,'(A,1X,I10)') ' >> ......................... - NAFVAREPS=',NAFVAREPS
  WRITE(NULOUT,'(A,1X,I10)') ' >> ......................... - NGPTOT=',NGPTOT
  WRITE(NULOUT,'(A)') ' VAREPS accumulated fields - norms BEFORE update'
  CALL FLUSH(NULOUT)

  CALL GPNORM2(NVDIAG,MVDIAG,GPPBUF)

  IFILE=9
  IFIELDS=NAFVAREPS
  LLDINOR=.FALSE.
  LLDSPOR=.FALSE.
  CALL SUGRIDG(IFILE,ZFIELD,LLDSPOR)

  ZD1 = 0.07_JPRB
  ZD2 = 0.21_JPRB
  ZD3 = 0.72_JPRB
  ZD4 = 1.89_JPRB

  DO JSTGLO=1,NGPTOT,NPROMA

    IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
    IST=1
    IPCT=1
    CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGPP)

    DO JV=1,NVDIAG
      IF(NVDIAGGB(JV) /= -999) THEN
        IFLDP=ISRCHEQ(IFIELDS,NAFVAREPSGC,1,NVDIAGGB(JV))
        WRITE(NULOUT,'(">> RESET_ACCFIE_VAREPS: JV,IFLDP=",2(I10,1X))') JV,IFLDP
        IF(IFLDP <= IFIELDS) THEN

! Define re-scaling factor for fields read from MARS (as in wrmlpplg.F90)

          IF (NVDIAGGB(JV) == NGRBSWL1 ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBSD  ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBLSP ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBCP  ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBSF  ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBSWL2) THEN
            ZSCALE = 1.0E-3_JPRB*ZD1/ZD2
          ELSEIF(NVDIAGGB(JV) == NGRBSR  ) THEN
            ZSCALE = 1.0_JPRB/RG
          ELSEIF(NVDIAGGB(JV) == NGRBE   ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBSWL3) THEN
            ZSCALE = 1.0E-3_JPRB*ZD1/ZD3
          ELSEIF(NVDIAGGB(JV) == NGRBSRC ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBRO  ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBSWL4) THEN
            ZSCALE = 1.0E-3_JPRB*ZD1/ZD4
          ELSEIF(NVDIAGGB(JV) == NGRBCSF ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBLSF ) THEN
            ZSCALE = 1.0E-3_JPRB
          ELSEIF(NVDIAGGB(JV) == NGRBFSR ) THEN
            ZSCALE = 1.0_JPRB/RG
          ELSEIF(NVDIAGGB(JV) == NGRBSDOR) THEN
            ZSCALE = 1.0_JPRB/RG
          ELSE
            ZSCALE = 1.0_JPRB
          ENDIF
          ZSCALER = 1.0_JPRB / ZSCALE

          DO JL=1,IEND
            ZGPP(JL,MVDIAG+JV-1) = ZSCALER*ZFIELD(JSTGLO+JL-1,JV)
          ENDDO
        ENDIF
      ENDIF
    ENDDO

    CALL SC2WRG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGPP)
  ENDDO 
  WRITE(NULOUT,'(A)') ' VAREPS accumulated fields - norms AFTER update'
  CALL FLUSH(NULOUT)
  CALL GPNORM2(NVDIAG,MVDIAG,GPPBUF)
ENDIF

IF (LHOOK) CALL DR_HOOK('RESET_ACCFIE_VAREPS',1,ZHOOK_HANDLE)

END SUBROUTINE RESET_ACCFIE_VAREPS
