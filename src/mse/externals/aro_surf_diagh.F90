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
!       Jun 2012 P.Marguinaud : Select PDG/Historic fields using LPGDFWR, LHISFWR
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NPROMA, NDGLG, NDGUXG, NDLON
USE YOMGEM   , ONLY : NGPTOT, NGPTOT_CAP, NGPTOTL
USE YOMCT0   , ONLY : NPROC, NSTOP, CNMEXP
USE YOMCT3   , ONLY : NSTEP
USE YOMMP0   , ONLY : MYPROC
USE YOMMP    , ONLY : N_REGIONS_NS, N_REGIONS_EW
USE YOMTRANS , ONLY : RDISTR_E
USE YOMOPH   , ONLY : LINC
USE YOMDYN   , ONLY : TSTEP
USE YOMARPHY , ONLY : LMPA
USE YOMPARAR , ONLY : NGPAR, MRAIN, MSNOW
USE YOMGPPB  , ONLY : GPARBUF
USE YOMMSE   , ONLY : LPGDFWR, LHISFWR

USE MODD_IO_SURF_ARO, ONLY : SURFEX_FIELD_BUF_DEALLOC, YSURFEX_CACHE_OUT, &
                           & LFMWRIT
USE MODD_DIAG_SURF_ATM_n,ONLY : NSTEP_DUMP_STATE


IMPLICIT NONE

!*       0.     DECLARATIONS
!               ------------

!*      0.1    declarations of arguments

!* Array dimensions
!  ----------------
REAL(KIND=JPRB) :: ZGPAR (NGPTOT,NGPAR)
REAL(KIND=JPRB) :: ZGPAR2 (NPROMA,NGPAR)
REAL(KIND=JPRB) :: ZINRAIN (NGPTOT), ZINSNOW (NGPTOT)

CHARACTER (LEN=16) :: YNMEXP
!integer
!-------
INTEGER(KIND=JPIM) :: INC,JLON,JF,IENDC,JKGLO,IE,IPTE,JA,IPROCNS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "aro_surf_diag.h"
#include "sc2rdg.intfb.h"
#include "wrmlppa.intfb.h"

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

IF ((NGPAR /= 0) .AND. (.NOT. LMPA)) THEN
!lecture du buffer
  DO JKGLO=1,NGPTOT,NPROMA
    IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG (GPARBUF,JKGLO,1 ,IENDC , ZGPAR2)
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
  IF (MYPROC <= IPROCNS*N_REGIONS_EW) &
    & CALL ARO_SURF_DIAG(LMPA,LPGDFWR,LHISFWR,NSTOP,NSTEP,INC,MYPROC,NGPTOT,ZINRAIN,ZINSNOW)
ELSE
  CALL ARO_SURF_DIAG(LMPA,LPGDFWR,LHISFWR,NSTOP,NSTEP,INC,MYPROC,NGPTOT,ZINRAIN,ZINSNOW)
  CALL WRMLPPA ('x')
  CALL SURFEX_FIELD_BUF_DEALLOC (YSURFEX_CACHE_OUT)
ENDIF

IF ( ANY(NSTEP == NSTEP_DUMP_STATE) )THEN
 IF (LFMWRIT) THEN
  IF (MYPROC <= IPROCNS*N_REGIONS_EW) &
    & CALL ARO_SURF_DIAG(LMPA,LPGDFWR,LHISFWR,NSTOP,NSTEP,INC, &
                       & MYPROC,NGPTOT,ZINRAIN,ZINSNOW,OSFXRESTART=.TRUE.)
 ELSE
  YNMEXP = CNMEXP
  CNMEXP = 'FULL            '
  CALL ARO_SURF_DIAG(LMPA,LPGDFWR,LHISFWR,NSTOP,NSTEP,INC, &
                   & MYPROC,NGPTOT,ZINRAIN,ZINSNOW,OSFXRESTART=.TRUE.)
  CALL WRMLPPA ('y')
  CALL SURFEX_FIELD_BUF_DEALLOC (YSURFEX_CACHE_OUT)
  CNMEXP = YNMEXP
 ENDIF
ENDIF


IF (LHOOK) CALL DR_HOOK('ARO_SURF_DIAGH',1,ZHOOK_HANDLE)

END SUBROUTINE ARO_SURF_DIAGH
