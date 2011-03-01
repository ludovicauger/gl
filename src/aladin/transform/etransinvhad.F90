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
!        C. Soci : 03-06-02 pruning
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 phasing for AL29

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP     ,ONLY : SPVOR    ,SPDIV     ,SPHV       ,SPSP   ,SPGFL   ,SPUB     ,SPVB
USE YOMDIM    ,ONLY : LADER      
USE YOMGMV    ,ONLY : GMV,GMVS
USE YOMGFL    ,ONLY : GFL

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

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF 
LOGICAL :: LLDERR,LLADGJ,LLBEHK,LLCFIL,LLP,LLABC,LLDEF,LLGHI,LLJKL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etransinv_mdlad.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVHAD',0,ZHOOK_HANDLE)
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
    CALL ETRANSINV_MDLAD(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPSP=SPSP,PSPHV=SPHV,&
     & PSPGFL=SPGFL,PGMV=GMV,PGMVS=GMVS,PGFL=GFL,&
     & LDERR=LLDERR,PSPMEANU=SPUB,PSPMEANV=SPVB)  
  ELSE
    CALL ABOR1(' ETRANSINVHAD - CONFIGURATION NOT SUPPORTED 1')
  ENDIF
ELSE
  CALL ABOR1(' ETRANSINVHAD - CONFIGURATION NOT SUPPORTED 2')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSINVHAD',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINVHAD
