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
!       Jul 2011 P.Marguinaud : SURFEX fields IO with WRMLPPA
!       Apr 2013 M. Hortal: No extension zone in grid-point space
!-------------------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!*       0.     DECLARATIONS
!               ------------


USE YOMDIM   , ONLY : NPROMA,NDGLG,NDGUXG,NDGUNG,NDLON
USE YEMDIM , ONLY : NNOEXTZY,  NNOEXTZX
USE YOMGEM, ONLY : NGPTOT, NGPTOT_CAP, NGPTOTL
USE YOMCT0   , ONLY : N_REGIONS_NS,N_REGIONS_EW,NPROC,NSTOP,LELAM
USE YOMCT3   , ONLY : NSTEP
USE YOMMP    , ONLY : MYPROC
USE YOMTRANS , ONLY : RDISTR_E
USE YOMOP    , ONLY : LINC
USE YOMDYN   , ONLY : TSTEP
USE YOMARPHY , ONLY : LMPA
USE YOMPARAR  , ONLY : NGPAR,MRAIN,MSNOW
USE YOMGPPB  , ONLY : GPARBUF
USE YOMMSE   , ONLY : LPGDFWR
USE QACTEX   , ONLY : LL_SODA

USE MODD_IO_SURF_ARO, ONLY : SURFEX_FIELD_BUF_DEALLOC, YSURFEX_CACHE_OUT, &
                           & LFMWRIT

IMPLICIT NONE

!*      0.1    declarations of arguments

!* Array dimensions
!  ----------------
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR
REAL(KIND=JPRB), DIMENSION (:,:),ALLOCATABLE :: ZGPAR2
REAL(KIND=JPRB), DIMENSION (NGPTOT) :: ZINRAIN,ZINSNOW

!integer
!-------
INTEGER(KIND=JPIM) :: INC,JLON,JF,IENDC,JKGLO,IE,IPTE,JA,IPROCNS
INTEGER(KIND=JPIM) :: IDLON, IDGLG, IGPTOT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "aro_surf_diag.h"
#include "sc2rdg.intfb.h"
#include "wrmlppa.intfb.h"

!initialisations
IF (LHOOK) CALL DR_HOOK('ARO_SURF_DIAGH',0,ZHOOK_HANDLE)
IF(LELAM) THEN
  IDGLG=NDGLG-NNOEXTZY
  IDLON=NDLON-NNOEXTZX
  IGPTOT=NGPTOT_CAP
ELSE
  IDGLG=NDGLG
  IDLON=NDLON
  IGPTOT=NGPTOT
ENDIF

! Compute number of processors dealing only with E-Zone exclusively (not surfex)
! for them aro_surfdiagh is not called
IPROCNS=N_REGIONS_NS
IF ( N_REGIONS_NS == NPROC ) THEN
  IPTE=0
  IE=INT(RDISTR_E*(IDGLG-NDGUXG))*IDLON
  DO JA = NPROC,1,-1
    IPTE=IPTE+NGPTOTL(JA,1)
    IF (IPTE <= IE) THEN
      IPROCNS=IPROCNS-1
    ENDIF
  ENDDO
ENDIF

IF ( .NOT. LL_SODA ) THEN
  IF (NGPAR /= 0) THEN
    ALLOCATE (ZGPAR(IGPTOT,NGPAR))
    ALLOCATE (ZGPAR2(NPROMA,NGPAR))
  ENDIF
  !lecture du buffer
  DO JKGLO=1,IGPTOT,NPROMA
    IENDC=MIN(NPROMA,IGPTOT-JKGLO+1)
    CALL SC2RDG (GPARBUF,JKGLO,1 ,IENDC , ZGPAR2)
    DO JF=1,NGPAR
      DO JLON=1,IENDC
        ZGPAR(JKGLO+JLON-1,JF)=ZGPAR2(JLON,JF)
      ENDDO
    ENDDO
  ENDDO
  !initialisation of fields necessary for surface diagnostics 
  IF ( .NOT.LMPA ) THEN
    DO JLON=1,IGPTOT
      ZINRAIN(JLON)=ZGPAR(JLON,MRAIN)
      ZINSNOW(JLON)=ZGPAR(JLON,MSNOW)
    ENDDO
  ELSE
    ZINRAIN=0._JPRB
    ZINSNOW=0._JPRB
  ENDIF
ELSE
  ZINRAIN=0._JPRB
  ZINSNOW=0._JPRB
ENDIF

IF (LINC) THEN
  INC=NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
ELSE
  INC=NSTEP
ENDIF

IF (LFMWRIT) THEN
  IF (MYPROC <= IPROCNS*N_REGIONS_EW) &
    & CALL ARO_SURF_DIAG(LMPA,LPGDFWR,NSTOP,NSTEP,INC,MYPROC,IGPTOT,ZINRAIN,ZINSNOW)
ELSE
  CALL ARO_SURF_DIAG(LMPA,LPGDFWR,NSTOP,NSTEP,INC,MYPROC,IGPTOT,ZINRAIN,ZINSNOW)
  CALL WRMLPPA ('x')
  CALL SURFEX_FIELD_BUF_DEALLOC (YSURFEX_CACHE_OUT)
ENDIF

IF ( .NOT. LL_SODA ) THEN
  IF (ALLOCATED(ZGPAR))  DEALLOCATE(ZGPAR)
  IF (ALLOCATED(ZGPAR2)) DEALLOCATE(ZGPAR2)
ENDIF

IF (LHOOK) CALL DR_HOOK('ARO_SURF_DIAGH',1,ZHOOK_HANDLE)

END SUBROUTINE ARO_SURF_DIAGH
