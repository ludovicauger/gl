SUBROUTINE ETRANSINVH(CDCONF)

!**** *ETRANSINVH * - Inverse transforms

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINVH(CDCONF)
!     ---------- 

!     Explicit arguments : CDCONF - configuration of work
!     --------------------
!        Called by STEPO/STEPOTL.


!     Externals.
!     ----------
!     ETRANSINV_MDL - transforms for thr model   
!     ETRANSINV_FP  - transforms for Full-Pos   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        Modified : 02-09-30 P. Smolikova (PGPAUX for d4 in NH)
!    R. El khatib : 03-04-24 Phasing with cy26
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LRFRIC , NOPGMR 
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,&
            &SP7VOR   ,SP7DIV   ,SPHV     ,SP5HV    ,SP7HV    ,&
            &SPSV     ,SP5SV    ,SP7SV    ,SPSP     ,SP5SP    ,&
            &SP7SP
USE YEMSP    , ONLY : SPUB,SPVB,SP5UB,SP5VB,SP7UB,SP7VB
USE YOMDIM     , ONLY : LADER   ,NGT0    ,NGT1     ,NFGPUA   ,&
 & NFLEVG   ,NFTHER   ,NFPASS   ,NUNDEFLD,NPROMA   ,NGPBLKS  ,&
 & NG3D5    ,NG2D5
USE YOMOMPDIST , ONLY : LOMPDIST, GPP ,GT5
USE YOMFPDIM , ONLY : NFPGT0B
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMFHD   , ONLY : LFGPHD
USE YOMAUX   , ONLY : LVDAUX    ,GPPAUX   ,NFVDAUX ,NFLDSLB2AUX,&
 & SPVDAUX

!     ------------------------------------------------------------------

IMPLICIT NONE

!  CDCONF(2:2) Definition for INVERSE LEGENDRE TRANSFORM 

!                      Spectral data 
!                  SPA3    SPA5    SPA7
!                 ------------------------
!   Derivatives  |Yes No |Yes No |Yes No | 
! ----------------------------------------
!                |       |       |       |
!    F       T0  | A  G  | B  H  | C  I  |
!    o D         |       |       |       |
!    u a         |-----------------------|
!    r t         |       |       |       |
!    i a     T5  | D  J  | E  K  | F  L  |
!    e           |       |       |       |
!    r           |-----------------------|

!     ------------------------------------------------------------------

! * DUMMY:
CHARACTER*9 CDCONF

!     ------------------------------------------------------------------

! * LOCAL:
LOGICAL :: LLDERR,LLADGJ,LLBEHK,LLCFIL,LLP
LOGICAL :: LLHFP
INTEGER_M :: IMAXFLDS,IFLDSGT1,IFLDSGT1AUX
INTEGER_M :: IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,ILT1,IIT1
INTEGER_M :: IAT1,ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,IGPUA,IVDAUX1
INTEGER_M :: JBLK,JLEV,JROF

INTERFACE
#include "etransinv_mdl.h"
#include "etransinv_fp.h"
END INTERFACE

!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER 
LLADGJ = CDCONF(2:2) == 'A'.OR.CDCONF(2:2) == 'D'.OR.CDCONF(2:2) == 'G'.OR.&
       & CDCONF(2:2) == 'J'.OR.CDCONF(2:2) == 'M'
LLBEHK = CDCONF(2:2) == 'B'.OR.CDCONF(2:2) == 'E'.OR.CDCONF(2:2) == 'H'.OR.&
       & CDCONF(2:2) == 'K'
LLCFIL = CDCONF(2:2) == 'C'.OR.CDCONF(2:2) == 'F'.OR.CDCONF(2:2) == 'I'.OR.&
       & CDCONF(2:2) == 'L'
LLP    = CDCONF(2:2) == 'P'

LLHFP =   (CDCONF(5:5) == 'A').OR.(CDCONF(5:5) == 'Z')&
     &.OR.(CDCONF(5:5) == 'P').OR.(CDCONF(5:5) == 'C')&
     &.OR.(CDCONF(5:5) == 'X').OR.(CDCONF(5:5) == 'E')

CALL INI2SCAN2M(CDCONF(8:8),LLHFP,&
               &IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,ILT1,IIT1,&
               &IAT1,ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,IGPUA,&
               &IFLDSGT1,IVDAUX1,IFLDSGT1AUX)


IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == '1') THEN
  IMAXFLDS=MAX(NGT0+NFGPUA,IFLDSGT1+NFGPUA,NFLDSLB2,&
              &NGT1+NFGPUA,2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG)
ELSEIF (CDCONF(3:3) == 'P') THEN
! Fullpos specific dimensionning
  IMAXFLDS=NFPGT0B
ELSE
  IMAXFLDS=1
ENDIF
IF (ALLOCATED(GPP)) THEN
  IF (SIZE(GPP) /= NPROMA*IMAXFLDS*NGPBLKS) DEALLOCATE(GPP)
ENDIF
IF (.NOT.ALLOCATED(GPP)) THEN
  ALLOCATE (GPP(NPROMA,IMAXFLDS,NGPBLKS))
!$OMP PARALLEL PRIVATE(JBLK,JLEV,JROF)
!$OMP DO
  DO JBLK=1,NGPBLKS
    DO JLEV=1,IMAXFLDS
      DO JROF=1,NPROMA
        GPP(JROF,JLEV,JBLK) = _ZERO_
      ENDDO
    ENDDO
  ENDDO
!$OMP END DO
!$OMP END PARALLEL
ENDIF
IF (LLBEHK .OR. (LLADGJ .AND.(CDCONF(3:3) == 'C' .OR. CDCONF(3:3) == 'D')))THEN
  IF (.NOT.ALLOCATED(GT5)) ALLOCATE (GT5(NPROMA,NG3D5*NFLEVG+NG2D5,NGPBLKS))
ENDIF

! Auxiliary fields required
IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == '1') THEN
  IMAXFLDS=3*MAX(IFLDSGT1AUX,NFLDSLB2AUX,NFLEVG*NFVDAUX)
ELSE
  IMAXFLDS=1
ENDIF
IF (ALLOCATED(GPPAUX)) THEN
  IF (SIZE(GPPAUX) /= NPROMA*IMAXFLDS*NGPBLKS) DEALLOCATE(GPPAUX)
ENDIF
IF (LVDAUX.AND..NOT.ALLOCATED(GPPAUX)) THEN
  ALLOCATE (GPPAUX(NPROMA,IMAXFLDS,NGPBLKS))
!$OMP PARALLEL PRIVATE(JBLK,JLEV,JROF)
!$OMP DO
  DO JBLK=1,NGPBLKS
    DO JLEV=1,IMAXFLDS
      DO JROF=1,NPROMA
        GPPAUX(JROF,JLEV,JBLK) = _ZERO_
      ENDDO
    ENDDO
  ENDDO
!$OMP END DO
!$OMP END PARALLEL
ENDIF
IF(LLADGJ) THEN
  IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == 'P'.OR.&
     &CDCONF(3:3) == '1') THEN
    IF (LVDAUX) THEN
      CALL ETRANSINV_MDL(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPMEANU=SPUB, &
      & PSPMEANV=SPVB,PSPSP=SPSP,PSPSV=SPSV,PSPHV=SPHV,PGP=GPP, &
      & PSPVDAUX=SPVDAUX,PGPAUX=GPPAUX,LDERR=LLDERR)
    ELSE
      CALL ETRANSINV_MDL(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPMEANU=SPUB, &
      & PSPMEANV=SPVB,PSPSP=SPSP,PSPSV=SPSV,PSPHV=SPHV,PGP=GPP,LDERR=LLDERR)
    ENDIF
  ELSEIF (CDCONF(3:3) == 'C' .OR. CDCONF(3:3) == 'D') THEN
    CALL ETRANSINV_MDL(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPMEANU=SPUB, &
    & PSPMEANV=SPVB,PSPSP=SPSP,PSPSV=SPSV,PSPHV=SPHV,PGP=GT5,LDERR=LLDERR)
  ELSE
    CALL ABOR1(' TRANSINVH - CONFIGURATION NOT SUPPORTED 1')
  ENDIF
ELSEIF(LLBEHK) THEN
  CALL ETRANSINV_MDL(PSPVOR=SP5VOR,PSPDIV=SP5DIV,PSPMEANU=SP5UB, &
  & PSPMEANV=SP5VB,PSPSP=SP5SP,PSPSV=SP5SV,PSPHV=SP5HV,PGP=GT5,LDERR=LLDERR)
ELSEIF(LLCFIL)THEN
  CALL ETRANSINV_MDL(PSPVOR=SP7VOR,PSPDIV=SP7DIV,PSPMEANU=SP7UB, &
  & PSPMEANV=SP7VB,PSPSP=SP7SP,PSPSV=SP7SV,PSPHV=SP7HV,PGP=GPP,LDERR=LLDERR)
ELSEIF(LLP) THEN
  ! Full-Pos
  CALL ETRANSINV_FP(GPP)
ELSE
  CALL ABOR1(' ETRANSINVH - CONFIGURATION NOT SUPPORTED 3')
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE ETRANSINVH
