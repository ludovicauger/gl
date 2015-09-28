!     ######################################################################
SUBROUTINE ARO_SURF_DIAGH(YDGEOMETRY,YDGFL,YDGFL5,YDSURF)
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
!       Jun 2012 P.Marguinaud : Select PDG/Historic fields using LPGDFWR, LHISFWR
!       O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!       O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT3   , ONLY : NSTEP
USE YOMMP0   , ONLY : NPROC, MYPROC, N_REGIONS_NS, N_REGIONS_EW
USE YOMRIP   , ONLY : YRRIP
USE YOMTRANS , ONLY : RDISTR_E
USE YOMOPH   , ONLY : YROPH
USE YOMARPHY , ONLY : YRARPHY
USE YOMPARAR , ONLY : YRPARAR
USE YOMGPPB  , ONLY : GPARBUF
USE YOMMSE   , ONLY : YRMSE

USE MODD_IO_SURF_ARO, ONLY : SURFEX_FIELD_BUF_DEALLOC, YSURFEX_CACHE_OUT,&
                           & LFMWRIT

IMPLICIT NONE

!*       0.     DECLARATIONS
!               ------------

!*      0.1    declarations of arguments

!* Array dimensions
!  ----------------
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
TYPE(TSURF), INTENT(INOUT) :: YDSURF
REAL(KIND=JPRB) :: ZGPAR (YDGEOMETRY%YRGEM%NGPTOT,YRPARAR%NGPAR)
REAL(KIND=JPRB) :: ZGPAR2 (YDGEOMETRY%YRDIM%NPROMA,YRPARAR%NGPAR)
REAL(KIND=JPRB) :: ZINRAIN (YDGEOMETRY%YRGEM%NGPTOT), ZINSNOW (YDGEOMETRY%YRGEM%NGPTOT)

!integer
!-------
INTEGER(KIND=JPIM) :: INC,JLON,JF,IENDC,JKGLO,IE,IPTE,JA,IPROCNS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "aro_surf_diag.h"
#include "sc2rdg.intfb.h"
#include "wrmlppa.intfb.h"

!initialisations
IF (LHOOK) CALL DR_HOOK('ARO_SURF_DIAGH',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(MRAIN=>YRPARAR%MRAIN, MSNOW=>YRPARAR%MSNOW, NGPAR=>YRPARAR%NGPAR, &
 & LMPA=>YRARPHY%LMPA, &
 & LPGDFWR=>YRMSE%LPGDFWR, LHISFWR=>YRMSE%LHISFWR, &
 & NDGLG=>YDDIM%NDGLG, NPROMA=>YDDIM%NPROMA, NDLON=>YDDIM%NDLON, &
 & NDGUXG=>YDDIM%NDGUXG, &
 & NGPTOT_CAP=>YDGEM%NGPTOT_CAP, NGPTOTL=>YDGEM%NGPTOTL, NGPTOT=>YDGEM%NGPTOT, &
 & TSTEP=>YRRIP%TSTEP, NSTOP=>YRRIP%NSTOP, LINC=>YROPH%LINC)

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

IF ((NGPAR /= 0) .AND. (.NOT. LMPA)) THEN
!lecture du buffer
  DO JKGLO=1,NGPTOT,NPROMA
    IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(YDGEOMETRY%YRDIM,GPARBUF,JKGLO,1 ,IENDC , ZGPAR2)
    DO JF=1,NGPAR
      DO JLON=1,IENDC
        ZGPAR(JKGLO+JLON-1,JF)=ZGPAR2(JLON,JF)
      ENDDO
    ENDDO
  ENDDO
!initialisation of fields necessary for surface diagnostics 
  DO JLON=1,NGPTOT_CAP
    ZINRAIN(JLON)=ZGPAR(JLON,MRAIN)
    ZINSNOW(JLON)=ZGPAR(JLON,MSNOW)
  ENDDO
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
  IF (MYPROC <= IPROCNS*N_REGIONS_EW)&
    & CALL ARO_SURF_DIAG(LMPA,LPGDFWR,LHISFWR,NSTOP,NSTEP,INC,MYPROC,NGPTOT,ZINRAIN,ZINSNOW)
ELSE
  CALL ARO_SURF_DIAG(LMPA,LPGDFWR,LHISFWR,NSTOP,NSTEP,INC,MYPROC,NGPTOT,ZINRAIN,ZINSNOW)
  CALL WRMLPPA(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,'x')
  CALL SURFEX_FIELD_BUF_DEALLOC (YSURFEX_CACHE_OUT)
ENDIF


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ARO_SURF_DIAGH',1,ZHOOK_HANDLE)

END SUBROUTINE ARO_SURF_DIAGH
