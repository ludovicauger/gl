SUBROUTINE READ_SPEC_FROMFA(YDGEOMETRY,YDGFL,YDML_GCONF,YDDYN,YDML_LBC,KSTEP,YD_SPEC,LDBACKGR)

! ------------------------------------------------------------------
!     Purpose.
!     --------
!       Read spectral fields from ARPEGE files, one file per range.
!       If LDBACKGR=F, the ARPEGE files contains the trajectory coming from
!       a "high resolution" run, transformed at the current
!       resolution by an ad-hoc procedure (for example FULL-POS).
!       If LDBACKGR=T, the ARPEGE files contains the background.

!     * INPUT:
!       KSTEP:     step numbering for the trajectory

!     * INPUT/OUTPUT:
!       YD_SPEC:   buffer to store the trajectory

!     * INPUT OPTIONAL:
!       LDBACKGR:  T (background file); F (trajectory file).

!     Author.
!     -------
!       K. Yessad, after routine READ_SPEC_FROMFA of Yannick Tremolet *ECMWF*
!       Original  : April 2005

!     Modifications.
!     --------------
!       K.Yessad  : June 2006   Possibility to read purely gp ARPEGE files
!       K. Yessad (July 2014): Move some variables.
!       O. Marsden Aug 2016  Removed use of SPA3
! ------------------------------------------------------------------

USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOMDYN                 , ONLY : TDYN
USE YEMLBC_MODEL             , ONLY : TELBC_MODEL
USE YOMGFL                 , ONLY : TGFL
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK
USE YOMLUN                 , ONLY : NULOUT
USE YOMMP0                 , ONLY : NPRINTLEV
USE YOMCT0                 , ONLY : LELAM, CNMEXP, LARPEGEF_RDGP_TRAJHR, LARPEGEF_RDGP_TRAJBG
USE YOMOPH0                , ONLY : CFNTRAJBG, CFNTRAJHR
!USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD

! ------------------------------------------------------------------

IMPLICIT NONE

<<<<<<< HEAD
TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for SUSPEC
TYPE(TGFL)          ,INTENT(INOUT) :: YDGFL
TYPE(TGFL)          ,INTENT(INOUT) :: YDGFL5
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KSTEP 
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YD_SPEC 
LOGICAL, OPTIONAL,    INTENT(IN)    :: LDBACKGR
=======
TYPE(GEOMETRY)               , INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for SUSPEC
TYPE(TGFL)                   , INTENT(INOUT) :: YDGFL
TYPE(MODEL_GENERAL_CONF_TYPE), INTENT(IN)    :: YDML_GCONF
TYPE(TDYN)                   , INTENT(IN)    :: YDDYN
TYPE(TELBC_MODEL)                , INTENT(IN)    :: YDML_LBC
INTEGER(KIND=JPIM)           , INTENT(IN)    :: KSTEP 
TYPE(SPECTRAL_FIELD)         , INTENT(INOUT) :: YD_SPEC 
LOGICAL, OPTIONAL,   INTENT(IN)    :: LDBACKGR
>>>>>>> mf-CY46T1_bf.02
! ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IFILE
CHARACTER(LEN=16)  :: CLFNTRAJHR_SAVE
CHARACTER(LEN=16)  :: CLFNTRAJBG_SAVE
CHARACTER(LEN=4)   :: CLSTEP
LOGICAL            :: LLBACKGR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suspec.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READ_SPEC_FROMFA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDDIMF=>YDML_GCONF%YRDIMF)
ASSOCIATE(NS1D=>YDDIMF%NS1D, NS3D=>YDDIMF%NS3D)
! ------------------------------------------------------------------

IF (NPRINTLEV >= 2) THEN
  WRITE(NULOUT,*) ' Entering READ_SPEC_FROMFA '
  CALL FLUSH(NULOUT)
ENDIF

IF (PRESENT(LDBACKGR)) THEN
  LLBACKGR=LDBACKGR
ELSE
  LLBACKGR=.FALSE.
ENDIF

IF (LLBACKGR) THEN

  ! * save CFNTRAJBG
  CLFNTRAJBG_SAVE=CFNTRAJBG

  ! * fill SPA3,SPSP,SPA1 with the background read on an ARPEGE file.
  !   This ARPEGE file is assumed to contain data at truncation NSMAX.
  !   The part of SUSPEC which is used is the same as for reading the
  !   initial files.
  IFILE=51
  WRITE(CLSTEP,'(I4.4)') KSTEP-1
  CFNTRAJBG='ICMRF'//CNMEXP(1:4)//CLSTEP//'    '

  IF (NPRINTLEV >= 2) THEN
    WRITE(NULOUT,'(A,A16)') ' READ_SPEC_FROMFA: read file ',CFNTRAJBG
    WRITE(NULOUT,'(A)') ' and copy on SPA3,SPSP,SPA1.'
  ENDIF
<<<<<<< HEAD
  CALL SUSPEC(YDGEOMETRY,YDGFL,YDGFL5,YD_SPEC,KFILE=IFILE,LDRDGRIDSP=LARPEGEF_RDGP_TRAJBG)
=======
  CALL SUSPEC(YDGEOMETRY,YDGFL,YDML_GCONF,YDDYN,YDML_LBC,YD_SPEC,KFILE=IFILE,LDRDGRIDSP=LARPEGEF_RDGP_TRAJBG)
>>>>>>> mf-CY46T1_bf.02

  ! * Restore the initial content of CFNTRAJBG
  CFNTRAJBG=CLFNTRAJBG_SAVE

ELSE

  IF (KSTEP > 1) THEN

    ! * save CFNTRAJHR
    CLFNTRAJHR_SAVE=CFNTRAJHR

    ! * fill SPA3,SPSP,SPA1 with the trajectory read on an ARPEGE file.
    !   This ARPEGE file is assumed to contain data at truncation NSMAX.
    !   The part of SUSPEC which is used is the same as for reading the
    !   initial files.
    IFILE=50
    WRITE(CLSTEP,'(I4.4)') KSTEP-1
    CFNTRAJHR='TRAJ'//CNMEXP(1:4)//CLSTEP//'    '

    IF (NPRINTLEV >= 2) THEN
      WRITE(NULOUT,'(A,A16)') ' READ_SPEC_FROMFA: read file ',CFNTRAJHR
      WRITE(NULOUT,'(A)') ' and copy on SPA3,SPSP,SPA1.'
    ENDIF

    IF (CFNTRAJHR == 'TRAJ'//CNMEXP(1:4)//'0000    ') THEN
      WRITE(NULOUT,'(A,A16,A)') ' File ',CFNTRAJHR,' should not be read!'
      CALL ABOR1(' READ_SPEC_FROMFA: ABOR1 called ')
    ENDIF

    CALL SUSPEC(YDGEOMETRY,YDGFL,YDML_GCONF,YDDYN,YDML_LBC,YD_SPEC,KFILE=IFILE,LDRDGRIDSP=LARPEGEF_RDGP_TRAJHR)

    ! * Restore the initial content of CFNTRAJHR
    CFNTRAJHR=CLFNTRAJHR_SAVE

  ENDIF

ENDIF

! * Transfer the content of SPA3,SPSP,SPA1 into YD_SPEC:
<<<<<<< HEAD
!YD_SPEC = SPA3
=======
!!YD_SPEC = SPA3
>>>>>>> mf-CY46T1_bf.02

! ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('READ_SPEC_FROMFA',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SPEC_FROMFA
