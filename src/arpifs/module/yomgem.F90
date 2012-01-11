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
!            : 1 = number of points proportional to sqrt(1-mu**2)
!            : 2 = number of points read on namelist namrgri

!     RNLGINC: increment to get non-linear grid

!     R4JP    inverse de delta(teta) approche a l'ordre 1
!     RC2P1   RSTRET*RSTRET+1.
!     RC2M1   RSTRET*RSTRET-1.
!     RCOR0   COMPONENT (0,0) OF CORIOLIS
!     RCOR1   COMPONENT (0,1) OF CORIOLIS
!     RCOR2   COMPONENT (1,1) OF CORIOLIS

!     RCOLON(NGPTOT) cosine of longitude on transformed sphere
!     RSILON(NGPTOT)   sine        "             "         "
!     RINDX (NGPTOT) Longitude index
!     RINDY (NGPTOT) Latitude index
!     RATATH(NGPTOT) RA*TAN(THETA) on real sphere
!     RATATX(NGPTOT) Curvature term for LAM (for u eq.)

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


!  REFLRHC :  reference length for critical relative humidity (cloud scheme)
!  REFLKUO, REFLCAPE, REFLRHC are ONLY to be used in the SETUP 
!  of TEQK and TEQC and TEQH

!  TEQK : ratio between REFLKUO and the model equivalent mesh size
!  TEQC : ratio between REFLCAPE and the model equivalent mesh size
!  TEQH : ratio between REFLRHC and the model equivalent mesh size

!  TEQK, TEQC, TEQH are to be used in the PHYSICS.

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
REAL(KIND=JPRB) :: RCOR2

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

REAL(KIND=JPRB) :: REFLRHC
REAL(KIND=JPRB) :: TEQH
REAL(KIND=JPRB) :: REFLKUO
REAL(KIND=JPRB) :: REFLCAPE
REAL(KIND=JPRB) :: TEQK
REAL(KIND=JPRB) :: TEQC

!     ------------------------------------------------------------------

!*    * DEFINING THE VERTICAL COORDINATE

!     VP00  : REFERENCE PRESSURE FOR DEFINING VERTICAL COORDINATE
!     VALH  : (0:NFLEVG)
!     VBH   : (0:NFLEVG) : B of the vertical coordinate
!     VETAH : (0:NFLEVG) ; VERTICAL COORDINATE = VALH+VBH
!     VFE_ETAH : version of VETAH used for VFE operators.
!     VETAF : (0:NFLEVG+1) ; VERTICAL COORDINATE ON LAYERS.
!     VFE_ETAF : version of VETAF used for VFE operators.
!     VCUICO: is used to compute denominators of weights
!             for semi-Lagrangian vertical interpolations
!             applied to full-level variables.
!     VCUICOH:is used to compute denominators of weights 
!             for semi-Lagrangian vertical interpolations
!             applied to half-level variables.
!     VSLD  : auxiliary quantity for SLHD interpolation weights on full levels
!     VSLDH : auxiliary quantity for SLHD interpolation weights on half levels
!     VSLDW : weights for SLHD vertical Laplacian smoother on full levels
!     VSLDWH: weights for SLHD vertical Laplacian smoother on half levels
!     VRDETAR: ratio (eta(lbar)-eta(lbar-1))/(eta(lbar-1)-eta(lbar-2)),
!              is used in the interpolation routine LAITVSPCQM to
!              ensure monotonicity and conservation properties.
!     VRLEVX: REAL(NRLEVX)
!     NVAUTF: NVAUTF(VRLEVX*eta) is the number of the layer (full level)
!             immediately above "eta", and is bounded by 1 and nflevg-1.
!     NVAUTH: NVAUTH(VRLEVX*eta) is the number of the interlayer (half level)
!             immediately above "eta", and is bounded by 0 and nflevg-1.
!     VAH   : (0:NFLEVG) ;  =VALH*VP00
!     VC    : (NFLEVG)   ;  =VAH(J)*VBH(J-1)-VAH(J-1)*VBH(J)
!     VDELB : (NFLEVG)   ;  =VBH(J)-VBH(J-1)
!     VDELA : (NFLEVG)   ;  =VAH(J)-VAH(J-1)
!     VAF   : like VAH but at full levels.
!     VBF   : like VBH but at full levels.
!     VFE_RDETAH: VFE_RDETAH(jlev)=1/(VFE_ETAH(jlev)-VFE_ETAH(jlev-1))
!     TOPPRES: REFERENCE "EVANESCENT" PRESSURE
!              TOPPRES allows to solve some calculations of singularities
!              when the top pressure of the model is zero (for ex. in
!              GPPREF, GPXYB, SUNHBMAT).

!     WE HAVE THEN FOR THE HALF LEVEL PRESSURE : VAH + VBH*(SURFACE PRESSURE)

!     NOTE THAT THE HALF LEVEL VALUE AT K+.5 IS VXXX(K)
!     (THE FULL LEVEL VALUES ARE FROM 1 TO NFLEVG)


TYPE TCSGEOM
  REAL(KIND=JPRB),POINTER :: RCOLON(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RSILON(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RINDX (:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RINDY (:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RATATH(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RATATX(:)     => NULL()
END TYPE TCSGEOM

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

TYPE TVETA
  REAL(KIND=JPRB),POINTER :: VETAH(:)      => NULL()
  REAL(KIND=JPRB),POINTER :: VFE_ETAH(:)   => NULL()
  REAL(KIND=JPRB),POINTER :: VETAF(:)      => NULL()
  REAL(KIND=JPRB),POINTER :: VFE_ETAF(:)   => NULL()
  REAL(KIND=JPRB),POINTER :: VFE_RDETAH(:) => NULL()
END TYPE TVETA

TYPE TVSLETA
  REAL(KIND=JPRB),POINTER :: VCUICO(:,:)   => NULL()
  REAL(KIND=JPRB),POINTER :: VCUICOH(:,:)  => NULL()
  REAL(KIND=JPRB),POINTER :: VSLD(:,:)     => NULL()
  REAL(KIND=JPRB),POINTER :: VSLDH(:,:)    => NULL()
  REAL(KIND=JPRB),POINTER :: VSLDW(:,:,:)  => NULL()
  REAL(KIND=JPRB),POINTER :: VSLDWH(:,:,:) => NULL()
  INTEGER(KIND=JPIM),POINTER :: NVAUTF(:)  => NULL()
  INTEGER(KIND=JPIM),POINTER :: NVAUTH(:)  => NULL()
  REAL(KIND=JPRB),POINTER :: VRDETAR(:)    => NULL()
  REAL(KIND=JPRB)         :: VRLEVX = 0
END TYPE TVSLETA
  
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

TYPE(TVSLETA)         :: YRVSLETA



! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------


SUBROUTINE DEALLO_TCSGEOM(YDCSGEOM)
TYPE(TCSGEOM),POINTER :: YDCSGEOM(:)
INTEGER(KIND=JPIM) :: J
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
END SUBROUTINE DEALLO_TCSGEOM


SUBROUTINE DEALLO_TCSGEOM_NB(YDCSGEOM)
TYPE(TCSGEOM) :: YDCSGEOM
IF(ASSOCIATED(YDCSGEOM%RCOLON)) DEALLOCATE(YDCSGEOM%RCOLON)
IF(ASSOCIATED(YDCSGEOM%RSILON)) DEALLOCATE(YDCSGEOM%RSILON)
IF(ASSOCIATED(YDCSGEOM%RINDX )) DEALLOCATE(YDCSGEOM%RINDX )
IF(ASSOCIATED(YDCSGEOM%RINDY )) DEALLOCATE(YDCSGEOM%RINDY )
IF(ASSOCIATED(YDCSGEOM%RATATH)) DEALLOCATE(YDCSGEOM%RATATH)
IF(ASSOCIATED(YDCSGEOM%RATATX)) DEALLOCATE(YDCSGEOM%RATATX)
END SUBROUTINE DEALLO_TCSGEOM_NB


SUBROUTINE DEALLO_TVAB(YDVAB)
TYPE(TVAB) :: YDVAB
IF(ASSOCIATED(YDVAB%VALH )) DEALLOCATE(YDVAB%VALH )
IF(ASSOCIATED(YDVAB%VBH  )) DEALLOCATE(YDVAB%VBH  )
IF(ASSOCIATED(YDVAB%VAH  )) DEALLOCATE(YDVAB%VAH  )
IF(ASSOCIATED(YDVAB%VC   )) DEALLOCATE(YDVAB%VC   )
IF(ASSOCIATED(YDVAB%VAF  )) DEALLOCATE(YDVAB%VAF  )
IF(ASSOCIATED(YDVAB%VBF  )) DEALLOCATE(YDVAB%VBF  )
IF(ASSOCIATED(YDVAB%VDELA)) DEALLOCATE(YDVAB%VDELA)
IF(ASSOCIATED(YDVAB%VDELB)) DEALLOCATE(YDVAB%VDELB)
END SUBROUTINE DEALLO_TVAB


SUBROUTINE DEALLO_TVETA(YDVETA)
TYPE(TVETA) :: YDVETA
IF(ASSOCIATED(YDVETA%VETAH     )) DEALLOCATE(YDVETA%VETAH     )
IF(ASSOCIATED(YDVETA%VETAF     )) DEALLOCATE(YDVETA%VETAF     )
IF(ASSOCIATED(YDVETA%VFE_ETAH  )) DEALLOCATE(YDVETA%VFE_ETAH  )
IF(ASSOCIATED(YDVETA%VFE_ETAF  )) DEALLOCATE(YDVETA%VFE_ETAF  )
IF(ASSOCIATED(YDVETA%VFE_RDETAH)) DEALLOCATE(YDVETA%VFE_RDETAH)
END SUBROUTINE DEALLO_TVETA


SUBROUTINE DEALLO_TVSLETA(YDVSLETA)
TYPE(TVSLETA) :: YDVSLETA
IF(ASSOCIATED(YDVSLETA%VCUICO )) DEALLOCATE(YDVSLETA%VCUICO )
IF(ASSOCIATED(YDVSLETA%VCUICOH)) DEALLOCATE(YDVSLETA%VCUICOH)
IF(ASSOCIATED(YDVSLETA%VSLD   )) DEALLOCATE(YDVSLETA%VSLD   )
IF(ASSOCIATED(YDVSLETA%VSLDH  )) DEALLOCATE(YDVSLETA%VSLDH  )
IF(ASSOCIATED(YDVSLETA%VSLDW  )) DEALLOCATE(YDVSLETA%VSLDW  )
IF(ASSOCIATED(YDVSLETA%VSLDWH )) DEALLOCATE(YDVSLETA%VSLDWH )
IF(ASSOCIATED(YDVSLETA%NVAUTF )) DEALLOCATE(YDVSLETA%NVAUTF )
IF(ASSOCIATED(YDVSLETA%NVAUTH )) DEALLOCATE(YDVSLETA%NVAUTH )
IF(ASSOCIATED(YDVSLETA%VRDETAR)) DEALLOCATE(YDVSLETA%VRDETAR)
END SUBROUTINE DEALLO_TVSLETA


!     ------------------------------------------------------------------
END MODULE YOMGEM
