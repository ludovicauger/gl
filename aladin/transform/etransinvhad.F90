SUBROUTINE ETRANSINVHAD(CDCONF)

!**** *ETRANSINVHAD * - Inverse transforms - adjoint

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINVHAD(CDCONF)
!     ---------- 

!     Explicit arguments : CDCONF - configuration of work
!     --------------------
!        Called by STEPOAD


!     Externals.
!     ----------
!     TRANSINV_MDLAD - transforms for thr model   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,&
            &SP7VOR   ,SP7DIV   ,SPHV     ,SP5HV    ,SP7HV    ,&
            &SPSV     ,SP5SV    ,SP7SV    ,SPSP     ,SP5SP    ,&
            &SP7SP
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMDIM     , ONLY : LADER   ,NGT0    ,NGT1     ,NFGPUA   ,&
 & NFLEVG   ,NFTHER   ,NFPASS   ,NUNDEFLD,NPROMA   ,NGPBLKS  ,&
 & NG3D5    ,NG2D5
USE YOMOMPDIST , ONLY : LOMPDIST, GPP ,GT5
USE YOMFP4   , ONLY : NGT1FP
USE YOMSC2   , ONLY : NFLDSLB2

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

CHARACTER*9 CDCONF


LOGICAL :: LLDERR,LLADGJ,LLBEHK,LLCFIL,LLP,LLABC,LLDEF,LLGHI,LLJKL
LOGICAL :: LLHFP
INTEGER_M :: IMAXFLDS,IFLDSGT1
INTEGER_M :: IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,ILT1,IIT1
INTEGER_M :: IAT1,ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,IGPUA

INTERFACE
#include "etransinv_mdlad.h"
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
LLABC  = CDCONF(2:2) == 'A'.OR.CDCONF(2:2) == 'B'.OR.CDCONF(2:2) == 'C'
LLDEF  = CDCONF(2:2) == 'D'.OR.CDCONF(2:2) == 'E'.OR.CDCONF(2:2) == 'F'
LLGHI  = CDCONF(2:2) == 'G'.OR.CDCONF(2:2) == 'H'.OR.CDCONF(2:2) == 'I'
LLJKL  = CDCONF(2:2) == 'J'.OR.CDCONF(2:2) == 'K'.OR.CDCONF(2:2) == 'L'


IF(LLADGJ) THEN
  IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B') THEN
    CALL ETRANSINV_MDLAD(SPVOR,SPDIV,SPSP,SPSV,SPHV,GPP,LLDERR,SPUB,SPVB)
  ELSE
    CALL ABOR1(' TRANSINVHAD - CONFIGURATION NOT SUPPORTED 1')
  ENDIF
ELSE
  CALL ABOR1(' TRANSINVHAD - CONFIGURATION NOT SUPPORTED 2')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ETRANSINVHAD
