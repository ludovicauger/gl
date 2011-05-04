!     ######################################################################
SUBROUTINE ARO_SURF_DIAGH     
!     #######################################################################

!!****  *ARO_SURF_DIAGH*  
!!
!!    PURPOSE
!!    -------
!       Interface to call externalized surface diagnostics from AROME via 
!       aro_surf_diag 
!       Created for the externalisation of the call to aro_surf_diag under stepo 
!!**  METHOD
!!    ------

!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!   
!!      
!!    AUTHOR
!!    ------
!!    R. Zaaboul
!!
!!    MODIFICATIONS
!!    -------------
!!      creation 16-Feb-2006
!       Sep 2006 L.Kraljevic : Check for LMPA to distinguish between ALADIN/AROME
!       Nov 2008 Y.Seity : Test if proc deals only with E zone before calling diag
!       Oct 2009 Y.Seity : Remove INPR* and ACPR* writting in surfex file
!       Nov 2009 A.Alias : adding arguments to ARO_SURF_DIAG
!-------------------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!*       0.     DECLARATIONS
!               ------------


USE YOMDIM   , ONLY : NPROMA,NDGLG,NDGUXG,NDLON
USE YOMGEM, ONLY : NGPTOT, NGPTOT_CAP, NGPTOTL
USE YOMCT0   , ONLY : N_REGIONS,N_REGIONS_NS,N_REGIONS_EW,NPROC,NSTOP, &
               &      LELAM
USE YOMCT3   , ONLY : NSTEP
USE YOMMP    , ONLY : MYPROC
USE YOMTRANS , ONLY : RDISTR_E
USE YOMOP    , ONLY : LINC
USE YOMDYN   , ONLY : TSTEP
USE YOMARPHY , ONLY : LMPA
USE YOMPARAR  , ONLY : NGPAR,MRAIN,MSNOW
USE YOMGPPB  , ONLY : GPARBUF

IMPLICIT NONE

!*      0.1    declarations of arguments

!* Array dimensions
!  ----------------
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR2
REAL(KIND=JPRB), DIMENSION (NGPTOT) :: ZINRAIN,ZINSNOW

!integer
!-------
INTEGER(KIND=JPIM) :: INC,IGPCOMP,JLON,JF,IENDC,JKGLO,IE,IPTE,JA,IPROCNS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "aro_surf_diag.h"
#include "sc2rdg.intfb.h"

!initialisations
IF (LHOOK) CALL DR_HOOK('ARO_SURF_DIAGH',0,ZHOOK_HANDLE)

! Compute number of processors dealing only with E-Zone exclusively (not surfex)
! for them aro_surfdiagh is not called
IPROCNS=N_REGIONS_NS
IF ( N_REGIONS_NS == NPROC ) THEN
  IPTE=0
  IE=INT(RDISTR_E*(NDGLG-NDGUXG))*NDLON
  DO JA = NPROC,1,-1
    IPTE=IPTE+NGPTOTL(JA,1)
    IF (IPTE <= IE) THEN
      IPROCNS=IPROCNS-1
    ENDIF
  ENDDO
ENDIF

IF (NGPAR /= 0) THEN
  ALLOCATE (ZGPAR(NGPTOT,NGPAR))
  ALLOCATE (ZGPAR2(NPROMA,NGPAR))
ENDIF
!lecture du buffer
DO JKGLO=1,NGPTOT,NPROMA
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  call flush(0)
  CALL SC2RDG (GPARBUF,JKGLO,1 ,IENDC , ZGPAR2)
  DO JF=1,NGPAR
    DO JLON=1,IENDC
      ZGPAR(JKGLO+JLON-1,JF)=ZGPAR2(JLON,JF)
    ENDDO
  ENDDO
ENDDO
!initialisation of fields necessary for surface diagnostics 
IF ( .NOT.LMPA ) THEN
  DO JLON=1,NGPTOT_CAP
    ZINRAIN(JLON)=ZGPAR(JLON,MRAIN)
    ZINSNOW(JLON)=ZGPAR(JLON,MSNOW)
  ENDDO
ELSE
  ZINRAIN=0._JPRB
  ZINSNOW=0._JPRB
ENDIF

    
IF (MYPROC <= IPROCNS*N_REGIONS_EW) THEN
 ! allocation du buffer

! calcul de la dimension des blocks NGPTOT
IF(.NOT.LELAM) THEN
   IGPCOMP=NGPTOT
ELSE
   IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

!initialisation of fields necessary for surface diagnostics 
IF (LINC) THEN
  INC=NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
ELSE
  INC=NSTEP
ENDIF

!diagnostiques de surface
CALL ARO_SURF_DIAG(LMPA,NSTOP,NSTEP,INC,MYPROC,NGPTOT,ZINRAIN,ZINSNOW)

ENDIF

IF (ALLOCATED(ZGPAR))  DEALLOCATE(ZGPAR)
IF (ALLOCATED(ZGPAR2)) DEALLOCATE(ZGPAR2)


IF (LHOOK) CALL DR_HOOK('ARO_SURF_DIAGH',1,ZHOOK_HANDLE)

END SUBROUTINE ARO_SURF_DIAGH
