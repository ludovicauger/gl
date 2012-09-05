MODULE YOMGEM

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    * Number of grid points

!     NGPTOT   : Total number of grid columns on a PE
!     NGPTOT_CAP  : Size of grid points arrays for ALADIN
!     NGPTOTMX : Maximum number of grid columns on any of the PEs
!     NGPTOTG  : Total number of grid columns on the Globe
!     NGPTOTL(NPRGPNS,NPRGPEW)  : Total number of grid columns on on eacch PE

INTEGER(KIND=JPIM) :: NGPTOT
INTEGER(KIND=JPIM) :: NGPTOT_CAP
INTEGER(KIND=JPIM) :: NGPTOTMX
INTEGER(KIND=JPIM) :: NGPTOTG
INTEGER(KIND=JPIM),ALLOCATABLE, TARGET :: NGPTOTL(:,:)

!     ------------------------------------------------------------------

!*    * Defining the transformed sphere

!     RMUCEN : MU OF THE POLE OF STRETCHING
!     RLOCEN : LONGITUDE OF THE POLE OF STRETCHING
!     RSTRET : STRETCHING FACTOR
!     NSTTYP : 1 = POLE OF STRETCHING, POLE OF THE COLLOCATION GRID
!                 AT THE NORTHERN POLE OF THE REAL EARTH.
!              2 = THE POLE OF STRETCHING IS ANYWHERE ON THE REAL EARTH
!             AND ON THE EQUATOR OF THE COLLOCATION GRID ON THE MERIDIAN PI.
!                  THE EQUATOR OF THE COLLOCATION GRID IS TANGENT
!             TO A PARALLEL OF THE EARTH.

!     NHTYP  : 0 = regular grid
!            : 2 = number of points read on namelist namrgri

!     RNLGINC: increment to get non-linear grid

!     R4JP    inverse de delta(teta) approche a l'ordre 1
!     RC2P1   RSTRET*RSTRET+1.
!     RC2M1   RSTRET*RSTRET-1.
!     RCOR0   COMPONENT (0,0) OF CORIOLIS
!     RCOR1   COMPONENT (0,1) OF CORIOLIS

!     NLOEN(NDGSAG:NDGENG)  : number of active points on a parallel
!     NLOENG(NDGSAG:NDGENG) : global version of NLOEN
!     NMEN(NDGSAG:NDGENG)   : associated cut-off wave number
!     NMENTC(NDGSAG:NDGENG) : same as NMEN but for truncation NTCMAX.
!     NMENG(NDGSAG:NDGENG)   : global version of NMEN
!     NDGLU(0:MAX(NSMAX,NMSMAX)) : number of active points in an hemisphere
!                          for a given wave number m
!     NSTAGP(NGPTOT)     : start position of latitude data for boundary fields
!     NTSTAGP(NGPTOT)    : start position of latitude data for boundary fields
!                          in C+I+E zone (ALADIN).

REAL(KIND=JPRB) :: RMUCEN
REAL(KIND=JPRB) :: RLOCEN
REAL(KIND=JPRB) :: RSTRET
INTEGER(KIND=JPIM) :: NSTTYP
INTEGER(KIND=JPIM) :: NHTYP
REAL(KIND=JPRB) :: RNLGINC
REAL(KIND=JPRB) :: R4JP
REAL(KIND=JPRB) :: RC2P1
REAL(KIND=JPRB) :: RC2M1
REAL(KIND=JPRB) :: RCOR0
REAL(KIND=JPRB) :: RCOR1

INTEGER(KIND=JPIM),ALLOCATABLE:: NLOEN(:)
INTEGER(KIND=JPIM),ALLOCATABLE,TARGET :: NLOENG(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NMEN(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NMENTC(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NMENG(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NDGLU(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NSTAGP(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NTSTAGP(:)

!     ------------------------------------------------------------------

!*    * Defining the transformed sphere: physics input

!  REFLRHC :  reference length for critical relative humidity (cloud scheme)
!  REFLKUO, REFLCAPE, REFLRHC are ONLY to be used in the SETUP 
!  of TEQK and TEQC and TEQH

!  TEQK : ratio between REFLKUO and the model equivalent mesh size
!  TEQC : ratio between REFLCAPE and the model equivalent mesh size
!  TEQH : ratio between REFLRHC and the model equivalent mesh size

!  TEQK, TEQC, TEQH are to be used in the PHYSICS.

REAL(KIND=JPRB) :: REFLRHC
REAL(KIND=JPRB) :: TEQH
REAL(KIND=JPRB) :: REFLKUO
REAL(KIND=JPRB) :: REFLCAPE
REAL(KIND=JPRB) :: TEQK
REAL(KIND=JPRB) :: TEQC

!     ------------------------------------------------------------------

!*    * Computational sphere horizontal geometry

!     RCOLON(NGPTOT) cosine of longitude on transformed sphere
!     RSILON(NGPTOT)   sine        "             "         "
!     RINDX (NGPTOT) Longitude index
!     RINDY (NGPTOT) Latitude index
!     RATATH(NGPTOT) RA*TAN(THETA) on real sphere
!     RATATX(NGPTOT) Curvature term for LAM (for u eq.)

TYPE TCSGEOM
  REAL(KIND=JPRB),POINTER :: RCOLON(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RSILON(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RINDX (:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RINDY (:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RATATH(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RATATX(:)     => NULL()
END TYPE TCSGEOM

!     ------------------------------------------------------------------

!*    * DEFINING THE VERTICAL COORDINATE: A and B

!     VP00  : REFERENCE PRESSURE FOR DEFINING VERTICAL COORDINATE
!     VALH  : (0:NFLEVG)
!     VBH   : (0:NFLEVG) : B of the vertical coordinate
!     VAH   : (0:NFLEVG) ;  =VALH*VP00
!     VC    : (NFLEVG)   ;  =VAH(J)*VBH(J-1)-VAH(J-1)*VBH(J)
!     VDELB : (NFLEVG)   ;  =VBH(J)-VBH(J-1)
!     VDELA : (NFLEVG)   ;  =VAH(J)-VAH(J-1)
!     VAF   : like VAH but at full levels.
!     VBF   : like VBH but at full levels.
!     TOPPRES: REFERENCE "EVANESCENT" PRESSURE
!              TOPPRES allows to solve some calculations of singularities
!              when the top pressure of the model is zero (for ex. in
!              GPPREF, GPXYB, SUNHBMAT).

!     WE HAVE THEN FOR THE HALF LEVEL PRESSURE : VAH + VBH*(SURFACE PRESSURE)

TYPE TVAB
  REAL(KIND=JPRB),POINTER :: VALH(:)       => NULL()
  REAL(KIND=JPRB),POINTER :: VBH(:)        => NULL()
  REAL(KIND=JPRB),POINTER :: VAH(:)        => NULL()
  REAL(KIND=JPRB),POINTER :: VC(:)         => NULL()
  REAL(KIND=JPRB),POINTER :: VAF(:)        => NULL()
  REAL(KIND=JPRB),POINTER :: VBF(:)        => NULL()
  REAL(KIND=JPRB),POINTER :: VDELA(:)      => NULL()
  REAL(KIND=JPRB),POINTER :: VDELB(:)      => NULL()
  REAL(KIND=JPRB)         :: VP00
  REAL(KIND=JPRB)         :: TOPPRES
END TYPE TVAB

!     ------------------------------------------------------------------

!*    * DEFINING THE VERTICAL COORDINATE: eta

!     VETAH : (0:NFLEVG) ; VERTICAL COORDINATE = VALH+VBH
!     VFE_ETAH : version of VETAH used for VFE operators.
!     VETAF : (0:NFLEVG+1) ; VERTICAL COORDINATE ON LAYERS.
!     VFE_ETAF : version of VETAF used for VFE operators.
!     VFE_RDETAH: VFE_RDETAH(jlev)=1/(VFE_ETAH(jlev)-VFE_ETAH(jlev-1))

TYPE TVETA
  REAL(KIND=JPRB),POINTER :: VETAH(:)      => NULL()
  REAL(KIND=JPRB),POINTER :: VFE_ETAH(:)   => NULL()
  REAL(KIND=JPRB),POINTER :: VETAF(:)      => NULL()
  REAL(KIND=JPRB),POINTER :: VFE_ETAF(:)   => NULL()
  REAL(KIND=JPRB),POINTER :: VFE_RDETAH(:) => NULL()
END TYPE TVETA

! define blocked and non-blocked (_NB) structures
! note that the blocked structure YRCSGEOM will be initialised to point into 
! the non-blocked structure YRCSGEOM_NB
TYPE(TCSGEOM),POINTER :: YRCSGEOM(:) => NULL()
TYPE(TCSGEOM)         :: YRCSGEOM_NB

! YRCSGEOMAD and YRCSGEOMAD_NB are required for LSLADREP=T adjoint
! note that the blocked structure YRCSGEOMAD will be initialised to point into 
! the non-blocked structure YRCSGEOMAD_NB
TYPE(TCSGEOM),POINTER :: YRCSGEOMAD(:) => NULL()
TYPE(TCSGEOM)         :: YRCSGEOMAD_NB

TYPE(TVAB   )         :: YRVAB

TYPE(TVETA  )         :: YRVETA


! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------


SUBROUTINE DEALLO_TCSGEOM(YDCSGEOM)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TCSGEOM),POINTER,INTENT(INOUT) :: YDCSGEOM(:)
INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('YOMGEM:DEALLO_TCSGEOM',0,ZHOOK_HANDLE)
IF(ASSOCIATED(YDCSGEOM))THEN
  DO J=1,SIZE(YDCSGEOM)
    NULLIFY(YDCSGEOM(J)%RCOLON)
    NULLIFY(YDCSGEOM(J)%RSILON)
    NULLIFY(YDCSGEOM(J)%RINDX )
    NULLIFY(YDCSGEOM(J)%RINDY )
    NULLIFY(YDCSGEOM(J)%RATATH)
    NULLIFY(YDCSGEOM(J)%RATATX)
  ENDDO
  DEALLOCATE(YDCSGEOM)
ENDIF
IF (LHOOK) CALL DR_HOOK('YOMGEM:DEALLO_TCSGEOM',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_TCSGEOM


SUBROUTINE DEALLO_TCSGEOM_NB(YDCSGEOM)
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TCSGEOM), INTENT(INOUT) :: YDCSGEOM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('YOMGEM:DEALLO_TCSGEOM_NB',0,ZHOOK_HANDLE)
CALL DEALLOCATE_IF_ASSOCIATED(YDCSGEOM%RCOLON)
CALL DEALLOCATE_IF_ASSOCIATED(YDCSGEOM%RSILON)
CALL DEALLOCATE_IF_ASSOCIATED(YDCSGEOM%RINDX )
CALL DEALLOCATE_IF_ASSOCIATED(YDCSGEOM%RINDY )
CALL DEALLOCATE_IF_ASSOCIATED(YDCSGEOM%RATATH)
CALL DEALLOCATE_IF_ASSOCIATED(YDCSGEOM%RATATX)
IF (LHOOK) CALL DR_HOOK('YOMGEM:DEALLO_TCSGEOM_NB',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_TCSGEOM_NB


SUBROUTINE DEALLO_TVAB(YDVAB)
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TVAB), INTENT(INOUT) :: YDVAB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('YOMGEM:DEALLO_TVAB',0,ZHOOK_HANDLE)
CALL DEALLOCATE_IF_ASSOCIATED(YDVAB%VALH )
CALL DEALLOCATE_IF_ASSOCIATED(YDVAB%VBH  )
CALL DEALLOCATE_IF_ASSOCIATED(YDVAB%VAH  )
CALL DEALLOCATE_IF_ASSOCIATED(YDVAB%VC   )
CALL DEALLOCATE_IF_ASSOCIATED(YDVAB%VAF  )
CALL DEALLOCATE_IF_ASSOCIATED(YDVAB%VBF  )
CALL DEALLOCATE_IF_ASSOCIATED(YDVAB%VDELA)
CALL DEALLOCATE_IF_ASSOCIATED(YDVAB%VDELB)
IF (LHOOK) CALL DR_HOOK('YOMGEM:DEALLO_TVAB',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_TVAB


SUBROUTINE DEALLO_TVETA(YDVETA)
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TVETA), INTENT(INOUT) :: YDVETA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('YOMGEM:DEALLO_TVETA',0,ZHOOK_HANDLE)
CALL DEALLOCATE_IF_ASSOCIATED(YDVETA%VETAH     )
CALL DEALLOCATE_IF_ASSOCIATED(YDVETA%VETAF     )
CALL DEALLOCATE_IF_ASSOCIATED(YDVETA%VFE_ETAH  )
CALL DEALLOCATE_IF_ASSOCIATED(YDVETA%VFE_ETAF  )
CALL DEALLOCATE_IF_ASSOCIATED(YDVETA%VFE_RDETAH)
IF (LHOOK) CALL DR_HOOK('YOMGEM:DEALLO_TVETA',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_TVETA

!     ------------------------------------------------------------------
END MODULE YOMGEM
