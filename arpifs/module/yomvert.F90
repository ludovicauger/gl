MODULE YOMVERT

USE PARKIND1 , ONLY : JPRB

IMPLICIT NONE

SAVE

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


!! scalar reference values moved out from type TVAB
REAL(KIND=JPRB)         :: VP00
REAL(KIND=JPRB)         :: TOPPRES

TYPE TVAB
  REAL(KIND=JPRB), ALLOCATABLE :: VALH(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VBH(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VAH(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VC(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VAF(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VBF(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VDELA(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VDELB(:)
END TYPE TVAB

!     ------------------------------------------------------------------

!*    * DEFINING THE VERTICAL COORDINATE: eta

!     VETAH : (0:NFLEVG) ; VERTICAL COORDINATE = VALH+VBH
!     VFE_ETAH : version of VETAH used for VFE operators.
!     VETAF : (0:NFLEVG+1) ; VERTICAL COORDINATE ON LAYERS.
!     VFE_ETAF : version of VETAF used for VFE operators.
!     VFE_RDETAH: VFE_RDETAH(jlev)=1/(VFE_ETAH(jlev)-VFE_ETAH(jlev-1))
!     VFE_ETAF_VDA: used if LVFE_VDA=T.

TYPE TVETA
  REAL(KIND=JPRB), ALLOCATABLE :: VETAH(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VFE_ETAH(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VETAF(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VFE_ETAF(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VFE_RDETAH(:)
  REAL(KIND=JPRB), ALLOCATABLE :: VFE_ETAF_VDA(:)
END TYPE TVETA

! -----------------------------------------------------------------------------

! * Matricial operators related to vertical discretisation in finite elements
!   (to compute integrals or derivatives):
! RINTE   : matricial operator for vertical integrations in the
!           finite element vertical discretisation.
! RDERI   : matricial operator for vertical first-order derivatives in the
!           finite element vertical discretisation.
!           Does not take account of top and bottom boundary conditions.
! RDERB   : version of RDERI taking account of top and bottom boundary conds.
! RDDERI  : matricial operator for vertical second-order derivatives in the
!           finite element vertical discretisation (NH model only).

! * Matricial operators related to vertical discretisation in finite elements
!   (to compute integrals or derivatives):
! RINTE    : matricial operator for vertical integrations in the
!            finite element vertical discretisation.
! RINTBF11 : alternate matricial operator "KINT" for vertical integrations,
!            operating on full levels, with given top and bottom BC.
!            input boundary conditions: (dX/deta)_0=0, (dX/deta)_{L+1}=0
!            output boundary conditions: KX_{0}=0
! RDERI    : matricial operator for vertical first-order derivatives in the
!            finite element vertical discretisation.
!            Does not take account of top and bottom boundary conditions.
! RDERB    : version of RDERI taking account of top and bottom boundary conds.
! RDDERI   : matricial operator for vertical second-order derivatives in the
!            finite element vertical discretisation (NH model only).
! RDERBH00 : matricial operator for vertical derivatives: on half levels.
!            input boundary conditions: X_0=0, X_L+1=X_L
!            output boundary conditions: none
! RDERBF00 : matricial operator for vertical derivatives: on full levels.
!            input boundary conditions: X_0=0, X_L+1=X_L
!            output boundary conditions: none
! RDERBF01 : matricial operator for vertical derivatives: on full levels.
!            input boundary conditions: X_0=0, (dX/deta)_{L+1}=0
!            output boundary conditions: DX_{L+1}=0
! RDDERBF01: matricial operator for 2nd order vertical derivatives: on full levels.
!            input boundary conditions: X_0=0, (dX/deta)_{L+1}=0
!            output boundary conditions: DDX_{L+1}=0

TYPE TVFE
  REAL(KIND=JPRB),ALLOCATABLE :: RINTE(:,:)
  REAL(KIND=JPRB),ALLOCATABLE :: RINTBF11 (:,:)
  REAL(KIND=JPRB),ALLOCATABLE :: RDERI(:,:)
  REAL(KIND=JPRB),ALLOCATABLE :: RDERB(:,:)
  REAL(KIND=JPRB),ALLOCATABLE :: RDDERI(:,:)
  REAL(KIND=JPRB),ALLOCATABLE :: RDERBH00 (:,:)
  REAL(KIND=JPRB),ALLOCATABLE :: RDERBF00 (:,:)
  REAL(KIND=JPRB),ALLOCATABLE :: RDERBF01 (:,:)
  REAL(KIND=JPRB),ALLOCATABLE :: RDDERBF01(:,:)
END TYPE TVFE



TYPE TVERTICAL_GEOM
  TYPE(TVAB) :: YRVAB 
  TYPE(TVETA):: YRVETA
  TYPE(TVFE) :: YRVFE 
END TYPE TVERTICAL_GEOM



TYPE(TVAB),  POINTER :: YRVAB  => NULL()
TYPE(TVETA), POINTER :: YRVETA => NULL()
TYPE(TVFE),  POINTER :: YRVFE  => NULL()


CONTAINS 

SUBROUTINE ALLOC_COPY_VERTICAL_GEOM( THIS, YDVAB, YDVETA, YDVFE )
  IMPLICIT NONE
  TYPE(TVERTICAL_GEOM),INTENT(INOUT) :: THIS
  TYPE(TVAB)          ,INTENT(IN)    :: YDVAB
  TYPE(TVETA)         ,INTENT(IN)    :: YDVETA
  TYPE(TVFE)          ,INTENT(IN)    :: YDVFE
  
  !! YRVAB, all arrays are 1D
  CALL ALLOC_SIZEOF_1D(THIS%YRVAB%VALH  , YDVAB%VALH  )
  CALL ALLOC_SIZEOF_1D(THIS%YRVAB%VBH   , YDVAB%VBH   )
  CALL ALLOC_SIZEOF_1D(THIS%YRVAB%VAH   , YDVAB%VAH   )
  CALL ALLOC_SIZEOF_1D(THIS%YRVAB%VC    , YDVAB%VC    )
  CALL ALLOC_SIZEOF_1D(THIS%YRVAB%VAF   , YDVAB%VAF   )
  CALL ALLOC_SIZEOF_1D(THIS%YRVAB%VBF   , YDVAB%VBF   )
  CALL ALLOC_SIZEOF_1D(THIS%YRVAB%VDELA , YDVAB%VDELA )
  CALL ALLOC_SIZEOF_1D(THIS%YRVAB%VDELB , YDVAB%VDELB )
  THIS%YRVAB%VALH  = YDVAB%VALH  
  THIS%YRVAB%VBH   = YDVAB%VBH   
  THIS%YRVAB%VAH   = YDVAB%VAH   
  THIS%YRVAB%VC    = YDVAB%VC    
  THIS%YRVAB%VAF   = YDVAB%VAF   
  THIS%YRVAB%VBF   = YDVAB%VBF   
  THIS%YRVAB%VDELA = YDVAB%VDELA 
  THIS%YRVAB%VDELB = YDVAB%VDELB 

  !! YRVETA, all arrays are 1D
  CALL ALLOC_SIZEOF_1D(THIS%YRVETA%VETAH        , YDVETA%VETAH        )
  CALL ALLOC_SIZEOF_1D(THIS%YRVETA%VFE_ETAH     , YDVETA%VFE_ETAH     )
  CALL ALLOC_SIZEOF_1D(THIS%YRVETA%VETAF        , YDVETA%VETAF        )
  CALL ALLOC_SIZEOF_1D(THIS%YRVETA%VFE_ETAF     , YDVETA%VFE_ETAF     )
  CALL ALLOC_SIZEOF_1D(THIS%YRVETA%VFE_RDETAH   , YDVETA%VFE_RDETAH   )
  CALL ALLOC_SIZEOF_1D(THIS%YRVETA%VFE_ETAF_VDA , YDVETA%VFE_ETAF_VDA )
  THIS%YRVETA%VETAH        = YDVETA%VETAH        
  THIS%YRVETA%VFE_ETAH     = YDVETA%VFE_ETAH     
  THIS%YRVETA%VETAF        = YDVETA%VETAF        
  THIS%YRVETA%VFE_ETAF     = YDVETA%VFE_ETAF     
  THIS%YRVETA%VFE_RDETAH   = YDVETA%VFE_RDETAH   
  THIS%YRVETA%VFE_ETAF_VDA = YDVETA%VFE_ETAF_VDA 

  !! YRVFE, all arrays are 2D
  CALL ALLOC_SIZEOF_2D(THIS%YRVFE%RINTE     ,  YDVFE%RINTE     )
  CALL ALLOC_SIZEOF_2D(THIS%YRVFE%RINTBF11  ,  YDVFE%RINTBF11  )
  CALL ALLOC_SIZEOF_2D(THIS%YRVFE%RDERI     ,  YDVFE%RDERI     )
  CALL ALLOC_SIZEOF_2D(THIS%YRVFE%RDERB     ,  YDVFE%RDERB     )
  CALL ALLOC_SIZEOF_2D(THIS%YRVFE%RDDERI    ,  YDVFE%RDDERI    )
  CALL ALLOC_SIZEOF_2D(THIS%YRVFE%RDERBH00  ,  YDVFE%RDERBH00  )
  CALL ALLOC_SIZEOF_2D(THIS%YRVFE%RDERBF00  ,  YDVFE%RDERBF00  )
  CALL ALLOC_SIZEOF_2D(THIS%YRVFE%RDERBF01  ,  YDVFE%RDERBF01  )
  CALL ALLOC_SIZEOF_2D(THIS%YRVFE%RDDERBF01 ,  YDVFE%RDDERBF01 )
  THIS%YRVFE%RINTE     =  YDVFE%RINTE     
  THIS%YRVFE%RINTBF11  =  YDVFE%RINTBF11  
  THIS%YRVFE%RDERI     =  YDVFE%RDERI     
  THIS%YRVFE%RDERB     =  YDVFE%RDERB     
  THIS%YRVFE%RDDERI    =  YDVFE%RDDERI    
  THIS%YRVFE%RDERBH00  =  YDVFE%RDERBH00  
  THIS%YRVFE%RDERBF00  =  YDVFE%RDERBF00  
  THIS%YRVFE%RDERBF01  =  YDVFE%RDERBF01  
  THIS%YRVFE%RDDERBF01 =  YDVFE%RDDERBF01 
  
END SUBROUTINE ALLOC_COPY_VERTICAL_GEOM 

SUBROUTINE DEALLOC_VERTICAL_GEOM( THIS )
  IMPLICIT NONE
  TYPE(TVERTICAL_GEOM),INTENT(INOUT) :: THIS
  
  !! YRVAB
  IF (ALLOCATED(THIS%YRVAB%VALH) ) DEALLOCATE(THIS%YRVAB%VALH  )
  IF (ALLOCATED(THIS%YRVAB%VBH)  ) DEALLOCATE(THIS%YRVAB%VBH   )
  IF (ALLOCATED(THIS%YRVAB%VAH)  ) DEALLOCATE(THIS%YRVAB%VAH   )
  IF (ALLOCATED(THIS%YRVAB%VC)   ) DEALLOCATE(THIS%YRVAB%VC    )
  IF (ALLOCATED(THIS%YRVAB%VAF)  ) DEALLOCATE(THIS%YRVAB%VAF   )
  IF (ALLOCATED(THIS%YRVAB%VBF)  ) DEALLOCATE(THIS%YRVAB%VBF   )
  IF (ALLOCATED(THIS%YRVAB%VDELA)) DEALLOCATE(THIS%YRVAB%VDELA )
  IF (ALLOCATED(THIS%YRVAB%VDELB)) DEALLOCATE(THIS%YRVAB%VDELB )

  !! YRVETA
  IF (ALLOCATED(THIS%YRVETA%VETAH)       ) DEALLOCATE(THIS%YRVETA%VETAH        )
  IF (ALLOCATED(THIS%YRVETA%VFE_ETAH)    ) DEALLOCATE(THIS%YRVETA%VFE_ETAH     )
  IF (ALLOCATED(THIS%YRVETA%VETAF)       ) DEALLOCATE(THIS%YRVETA%VETAF        )
  IF (ALLOCATED(THIS%YRVETA%VFE_ETAF)    ) DEALLOCATE(THIS%YRVETA%VFE_ETAF     )
  IF (ALLOCATED(THIS%YRVETA%VFE_RDETAH)  ) DEALLOCATE(THIS%YRVETA%VFE_RDETAH   )
  IF (ALLOCATED(THIS%YRVETA%VFE_ETAF_VDA)) DEALLOCATE(THIS%YRVETA%VFE_ETAF_VDA )

  !! YRVFE
  IF (ALLOCATED(THIS%YRVFE%RINTE)    ) DEALLOCATE(THIS%YRVFE%RINTE     )
  IF (ALLOCATED(THIS%YRVFE%RINTBF11) ) DEALLOCATE(THIS%YRVFE%RINTBF11  )
  IF (ALLOCATED(THIS%YRVFE%RDERI)    ) DEALLOCATE(THIS%YRVFE%RDERI     )
  IF (ALLOCATED(THIS%YRVFE%RDERB)    ) DEALLOCATE(THIS%YRVFE%RDERB     )
  IF (ALLOCATED(THIS%YRVFE%RDDERI)   ) DEALLOCATE(THIS%YRVFE%RDDERI    )
  IF (ALLOCATED(THIS%YRVFE%RDERBH00) ) DEALLOCATE(THIS%YRVFE%RDERBH00  )
  IF (ALLOCATED(THIS%YRVFE%RDERBF00) ) DEALLOCATE(THIS%YRVFE%RDERBF00  )
  IF (ALLOCATED(THIS%YRVFE%RDERBF01) ) DEALLOCATE(THIS%YRVFE%RDERBF01  )
  IF (ALLOCATED(THIS%YRVFE%RDDERBF01)) DEALLOCATE(THIS%YRVFE%RDDERBF01 )

  
END SUBROUTINE DEALLOC_VERTICAL_GEOM 


!! helper routines
SUBROUTINE ALLOC_SIZEOF_1D(DEST,SOURCE)
  IMPLICIT NONE
  REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT) ::  DEST(:)
  REAL(KIND=JPRB), ALLOCATABLE, INTENT(IN)  ::  SOURCE(:)

  INTEGER :: DIM1_MIN, DIM1_MAX

  !! allocate array with proper bounds
  DIM1_MIN = LBOUND(SOURCE,1)
  DIM1_MAX = UBOUND(SOURCE,1)
  ALLOCATE( DEST(DIM1_MIN:DIM1_MAX) ) 

END SUBROUTINE ALLOC_SIZEOF_1D

SUBROUTINE ALLOC_SIZEOF_2D(DEST,SOURCE)
  IMPLICIT NONE
  REAL(KIND=JPRB), ALLOCATABLE, INTENT(OUT) ::  DEST(:,:)
  REAL(KIND=JPRB), ALLOCATABLE, INTENT(IN)  ::  SOURCE(:,:)

  INTEGER :: DIM1_MIN, DIM1_MAX, DIM2_MIN, DIM2_MAX

  !! allocate array with proper bounds
  DIM1_MIN = LBOUND(SOURCE,1)
  DIM1_MAX = UBOUND(SOURCE,1)
  DIM2_MIN = LBOUND(SOURCE,2)
  DIM2_MAX = UBOUND(SOURCE,2)
  ALLOCATE( DEST(DIM1_MIN:DIM1_MAX, DIM2_MIN:DIM2_MAX) ) 

END SUBROUTINE ALLOC_SIZEOF_2D

END MODULE YOMVERT
