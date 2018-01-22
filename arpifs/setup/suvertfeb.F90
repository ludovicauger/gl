SUBROUTINE SUVERTFEB(&
  & YDVETA,YDDIMV, KTYPE,KVERBOSE,&
  & KFLEV_IN,PETA_IN,KTYPE_IN,&
  & KFLEV_OUT,PETA_OUT,&
  & PETA_TOP,PETA_BOT,&
  & KORDER_IN,KORDER_OUT,&
  & KTBC_IN,KBBC_IN,KTBC_OUT,KBBC_OUT,&
  & POPER)

!**** *SUVERTFEB*  - define VFE vertical operator (B-splines)

!**   Interface.
!     ----------

!     *CALL* SUVERTFEB

!     Explicit arguments :
!     --------------------
!      * INPUT:
!        KTYPE                     : TYPE OF OPERATOR:
!                                    KTYPE = -1 INTEGRAL OPERATOR
!                                    KTYPE =  1 FIRTS  ORDER DERIVATIVE OPERATOR
!                                    KTYPE =  2 SECOND ORDER DERIVATIVE OPERATOR
!        KVERBOSE                  : Level of printings: 0 - standard, 1- more, 2-data for plotting
!        KFLEV_IN                  : NUMBER OF INPUT LEVELS OF OPERATOR
!        PETA_IN                   : VALUES OF INPUT ETA LEVELS
!        KTYPE_IN                  : 0 = value , 1=derivative
!        KFLEV_OUT                 : NUMBER OF OUTPUT LEVELS OF OPERATOR
!        PETA_OUT                  : VALUES OF OUTPUT ETA LEVELS
!        PETA_TOP                  : MODEL TOP AS SEEN FROM OPERATOR POINT OF VIEW
!        PETA_BOT                  : MODEL BOTTOM AS SEEN FROM OPERATOR POINT OF VIEW
!        KORDER_IN                 : ORDER OF SPLINE TO APPROXIMATE OF INPUT VECTOR
!        KORDER_OUT                : ORDER OF SPLINE TO APPROXIMATE OF OUTPUT VECTOR
!        KTBC_IN                   : TOP BOUNDARY TYPE CONDITION OF INPUT VECTOR
!        KBBC_IN                   : BOTTOM BOUNDARY TYPE CONDITION OF INPUT VECTOR
!        KTBC_OUT                  : TOP BOUNDARY TYPE CONDITION OF OUTPUT VECTOR
!        KBBC_OUT                  : BOTTOM BOUNDARY TYPE CONDITION OF OUTPUT VECTOR

!        Additional info about KTBC_IN to KBBC_OUT:
!        K[TBC|BBC]_[IN|OUT] =  1       -     value of function at relevant point is zero
!                            =  2       -     value of derivative at relevant point is zero
!                            =  0       -     no boundary condition assumed

!      * OUTPUT:
!        POPER                     : VFE OPERATOR (ACCORDING KTYPE)

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        LACE/SHMU/ZAMG

!     Author.
!     -------
!        Jozef Vivoda, SHMU/LACE 
!        Original : 2010-09

!     Modifications.
!     --------------
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE YOMVERT  , ONLY : TVETA
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMP0   , ONLY : LOUTPUT, NPRINTLEV
USE YOMCVER  , ONLY : LVFE_VDA, LVFE_APPROX
USE YOMLUN   , ONLY : NULOUT
USE SUVFE_HLP, ONLY : SETGP2VFE, SETTM

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVETA)       , INTENT(INOUT) :: YDVETA
TYPE(TDIMV)       , INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM), INTENT(IN) :: KTYPE
INTEGER(KIND=JPIM), INTENT(IN) :: KVERBOSE
INTEGER(KIND=JPIM), INTENT(IN) :: KFLEV_IN
REAL   (KIND=JPRB), INTENT(IN) :: PETA_IN(KFLEV_IN)
INTEGER(KIND=JPIM), INTENT(IN) :: KTYPE_IN(KFLEV_IN)
INTEGER(KIND=JPIM), INTENT(IN) :: KFLEV_OUT
REAL   (KIND=JPRB), INTENT(IN) :: PETA_OUT(KFLEV_OUT)
REAL   (KIND=JPRB), INTENT(IN) :: PETA_TOP
REAL   (KIND=JPRB), INTENT(IN) :: PETA_BOT
INTEGER(KIND=JPIM), INTENT(IN) :: KORDER_IN
INTEGER(KIND=JPIM), INTENT(IN) :: KORDER_OUT
INTEGER(KIND=JPIM), INTENT(IN) :: KTBC_IN
INTEGER(KIND=JPIM), INTENT(IN) :: KBBC_IN
INTEGER(KIND=JPIM), INTENT(IN) :: KTBC_OUT
INTEGER(KIND=JPIM), INTENT(IN) :: KBBC_OUT
REAL   (KIND=JPRB), INTENT(OUT):: POPER(KFLEV_OUT,KFLEV_IN)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM)           :: JLEV, J
INTEGER(KIND=JPIM)           :: IORDER_W
INTEGER(KIND=JPIM)           :: IBASIS_W, IBASIS_IN, IBASIS_OUT
INTEGER(KIND=JPIM)           :: IKNOT_W , IKNOT_IN , IKNOT_OUT
INTEGER(KIND=JPIM)           :: IBC_W   , IBC_IN   , IBC_OUT
INTEGER(KIND=JPIM)           :: IOFF_W  , IOFF_IN  , IOFF_OUT

INTEGER(KIND=JPIM)           :: ITYPE_OUT(KFLEV_OUT)      ! 0 = value , 1=derivative

!-------
! Z_IN(I,J) - I - i-th spline, J - j-th segment, k-th coefficient
!              - linear spline (i-th spline on j-th segment)
!                Spline_(i,j) = Z_IN(I,J,1) + Z_IN(I,J,2)*t 
!              - cubic spline 
!                Spline_(i,j) = Z_IN(I,J,1) + Z_IN(I,J,2)*t + Z_IN(I,J,3)*t*t + Z_IN(I,J,4)*t*t*t
!-------

! knots sequences
REAL(KIND=JPRB), ALLOCATABLE :: ZKNOT_W  (:)
REAL(KIND=JPRB), ALLOCATABLE :: ZKNOT_IN  (:)
REAL(KIND=JPRB), ALLOCATABLE :: ZKNOT_OUT  (:)

! spline coefficients
REAL(KIND=JPRB), ALLOCATABLE :: Z_IN(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_OUT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_W(:,:,:)

! local interval coordinate transformation matrices
REAL(KIND=JPRB), ALLOCATABLE :: ZTM_IN(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTM_OUT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTM_W(:,:)

! aux.
REAL(KIND=JPRB) :: ZTINY, ZEPS, ZDET
REAL(KIND=JPRB), ALLOCATABLE   :: ZWORK  (:)

! VFE matrices
REAL(KIND=JPRB) :: ZA(KFLEV_IN,KFLEV_IN)
REAL(KIND=JPRB) :: ZB(KFLEV_IN,KFLEV_IN)

! transformation matrix GP -> VFE
REAL(KIND=JPRB) :: ZGP2VFE(KFLEV_IN ,KFLEV_IN)
! transformation matrix VFE -> GP
REAL(KIND=JPRB) :: ZVFE2GP(KFLEV_OUT,KFLEV_IN)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suvfe_matrix.intfb.h"
#include "suvfe_cpsplines.intfb.h"
#include "suvfe_knot.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERTFEB',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!     ------------------------------------------------------------------


WRITE(NULOUT,*) "----- SUVERTFEB ----------------"
IF( KTYPE == -1 )THEN
  WRITE(NULOUT,*) " VFE integral operator"
ELSEIF( KTYPE == 1 )THEN
  WRITE(NULOUT,*) " VFE first derivative operator"
ELSEIF( KTYPE == 2 )THEN
  WRITE(NULOUT,*) " VFE second derivative operator"
ELSE
  CALL ABOR1("ERROR IN SUVERTFEB: unknown operator type required ...")
ENDIF
IF( KTBC_IN == 1 )THEN
  WRITE(NULOUT,*) "Basis functions of input vector are zero at the top"
ENDIF
IF( KBBC_IN == 1 )THEN
  WRITE(NULOUT,*) "Basis functions of input vector are zero at the bottom"
ENDIF
IF( KTBC_OUT == 1 )THEN
  WRITE(NULOUT,*) "Basis functions of output product are zero at the top"
ENDIF
IF( KBBC_OUT == 1 )THEN
  WRITE(NULOUT,*) "Basis functions of output product are zero at the bottom"
ENDIF

ZTINY = TINY(1.0_JPRB)
ZEPS  = 10.0_JPRB*ZTINY

! ------------------------------------------
! input basis functions (general)
! ------------------------------------------
IBC_IN     = 0
IOFF_IN    = 0
IF( KTBC_IN > 0 )THEN
  ! f(0) = 0
  IBC_IN     = IBC_IN + 1
  IOFF_IN    = 1
ENDIF
IF( KBBC_IN > 0 )THEN
  IBC_IN     = IBC_IN + 1
ENDIF
IBASIS_IN  = KFLEV_IN  + IBC_IN
IKNOT_IN   = IBASIS_IN + KORDER_IN

IF( KORDER_IN < 1 )THEN
  CALL ABOR1("ERROR IN SUVERTFEB: ORDER OF SPLINE MUST BE 2 AND HIGHER ...")
ENDIF

WRITE(NULOUT,*) "input splines, order:",KORDER_IN," number:",IBASIS_IN

! ------------------------------------------
! output basis functions 
! ------------------------------------------
IBC_OUT     = 0
IOFF_OUT    = 0
IF( KTBC_OUT > 0 )THEN
  IBC_OUT     = IBC_OUT + 1
  IOFF_OUT    = 1
ENDIF
IF( KBBC_OUT > 0 )THEN
  IBC_OUT     = IBC_OUT + 1
ENDIF
IBASIS_OUT  = KFLEV_IN + IBC_OUT       ! be carefull KFLEV_IN is correct at this place
IKNOT_OUT   = IBASIS_OUT + KORDER_OUT

IF( KORDER_OUT < 1 )THEN
  CALL ABOR1("ERROR IN SUVERTFEB: ORDER OF SPLINE MUST BE 2 AND HIGHER ...")
ENDIF

WRITE(NULOUT,*) "output splines, order:",KORDER_OUT," number:",IBASIS_OUT

! ------------------------------------------
! weighting functions
! ------------------------------------------
IBC_W     = IBC_OUT                ! number of boundary conditions
IBASIS_W  = IBASIS_OUT             ! number of input informations
IORDER_W  = KORDER_OUT             ! order of spline of weigting functions
IKNOT_W   = IKNOT_OUT              ! size of needed know sequence
IOFF_W    = IOFF_OUT               ! offset in basis functions indexing

IF( IORDER_W < 1 )THEN
  CALL ABOR1("ERROR IN SUVERTFEB: ORDER OF SPLINE MUST BE 2 AND HIGHER ...")
ENDIF

WRITE(NULOUT,*) "weighting splines, order:",IORDER_W," number:",IBASIS_W

!-------------------------
! transformation matrices (for coordinate transformations)
! this is done to minimize rounding errors
! during polynomial multiplications and other operations.
! If we perform operation on any polynomial
! above given interval we always transform
! polynomial to be expressed in coordinate t=<0,1>
! on given interval.
!-------------------------
ALLOCATE( ZTM_IN(KORDER_IN,KORDER_IN) )
CALL SETTM(KORDER_IN,ZTM_IN)

ALLOCATE( ZTM_OUT(KORDER_OUT,KORDER_OUT) )
CALL SETTM(KORDER_OUT,ZTM_OUT)

ALLOCATE( ZTM_W(IORDER_W,IORDER_W) )
CALL SETTM(IORDER_W,ZTM_W)

!------------------------------------
!  compute knots
!------------------------------------
ALLOCATE( ZKNOT_IN(IKNOT_IN ) )

IF( IBASIS_IN == NFLEVG+2 .AND. KFLEV_IN == NFLEVG+2 .AND. LVFE_VDA .AND. KORDER_IN == 4 )THEN
  CALL SUVFE_KNOT(2, IBASIS_IN, KORDER_IN, KFLEV_IN, YDVETA%VFE_ETAF_VDA, ZKNOT_IN )
ELSE
  CALL SUVFE_KNOT(2, IBASIS_IN, KORDER_IN, KFLEV_IN, PETA_IN, ZKNOT_IN )
ENDIF

! JV WARNING (DBG) - is PETA_IN correct at this place ???
ALLOCATE( ZKNOT_OUT(IKNOT_OUT ) )
IF( IBASIS_OUT == NFLEVG+2 .AND. KFLEV_IN == NFLEVG+2 .AND. LVFE_VDA .AND. KORDER_OUT == 4 )THEN
  CALL SUVFE_KNOT(2, IBASIS_OUT, KORDER_OUT, KFLEV_IN, YDVETA%VFE_ETAF_VDA, ZKNOT_OUT )
ELSE
  CALL SUVFE_KNOT(2, IBASIS_OUT, KORDER_OUT, KFLEV_IN, PETA_IN, ZKNOT_OUT )
ENDIF

ALLOCATE( ZKNOT_W(IKNOT_W  ) )
IF( IBASIS_W == NFLEVG+2 .AND. KFLEV_IN == NFLEVG+2 .AND. LVFE_VDA .AND. IORDER_W == 4 )THEN
  CALL SUVFE_KNOT(2, IBASIS_W, IORDER_W, KFLEV_IN, YDVETA%VFE_ETAF_VDA, ZKNOT_W )
ELSE
  CALL SUVFE_KNOT(2, IBASIS_W, IORDER_W, KFLEV_IN, PETA_IN, ZKNOT_W )
ENDIF

!-------------------------
! compute basis functions
!-------------------------
ALLOCATE( Z_W     (IBASIS_W  ,IORDER_W  ,IORDER_W  ))
ALLOCATE( Z_IN    (IBASIS_IN ,KORDER_IN ,KORDER_IN ))
ALLOCATE( Z_OUT   (IBASIS_OUT,KORDER_OUT,KORDER_OUT))

WRITE(NULOUT,*) "SHAPE Z_W  :",SHAPE(Z_W  )
WRITE(NULOUT,*) "SHAPE Z_IN :",SHAPE(Z_IN )
WRITE(NULOUT,*) "SHAPE Z_OUT:",SHAPE(Z_OUT)

CALL SUVFE_CPSPLINES(IORDER_W  ,IBASIS_W  ,ZTM_W  ,ZKNOT_W  ,Z_W  )
CALL SUVFE_CPSPLINES(KORDER_IN ,IBASIS_IN ,ZTM_IN ,ZKNOT_IN ,Z_IN )
CALL SUVFE_CPSPLINES(KORDER_OUT,IBASIS_OUT,ZTM_OUT,ZKNOT_OUT,Z_OUT)

!-------------------------
! boundary conditions involvement
!-------------------------
! set first basis function t 0
! for integral operator

IF( KTBC_IN  == 1 )THEN
  Z_IN (       1,:,:) = 0.0_JPRB
ENDIF

IF( KBBC_IN  == 1 )THEN
  Z_IN ( IBASIS_IN,:,:) = 0.0_JPRB
ENDIF

IF( KTBC_OUT  == 1 )THEN
  Z_OUT (       1,:,:) = 0.0_JPRB
ENDIF

IF( KBBC_OUT  == 1 )THEN
  Z_OUT ( IBASIS_OUT,:,:) = 0.0_JPRB
ENDIF


!-------------------------
! allocations
!-------------------------
ALLOCATE( ZWORK  (2*(KFLEV_IN+3)   ) )

! -----
! loop over knot intervals that cover the domain
! (we skip zero size intervals)
! -----
ZA    = 0.0_JPRB
ZB    = 0.0_JPRB

!-----------------
! derivate operator
!-----------------
! mass matrix 
CALL SUVFE_MATRIX( &
 & 0, &
 & IKNOT_OUT,ZKNOT_OUT,KORDER_OUT,ZTM_OUT,IBASIS_OUT,IOFF_OUT,Z_OUT,  &
 & IKNOT_W,ZKNOT_W,IORDER_W,ZTM_W,IBASIS_W,IOFF_W,Z_W,  &
 & KFLEV_IN,ZA   )

! stiffness matrix
CALL SUVFE_MATRIX( &
 & KTYPE, &
 & IKNOT_IN,ZKNOT_IN,KORDER_IN,ZTM_IN,IBASIS_IN,IOFF_IN,Z_IN,  &
 & IKNOT_W,ZKNOT_W,IORDER_W,ZTM_W,IBASIS_W,IOFF_W,Z_W,  &
 & KFLEV_IN,ZB   )

! GP -> VFE (der)
CALL SETGP2VFE(LVFE_APPROX,KFLEV_IN,KFLEV_IN,PETA_IN,KTYPE_IN,KORDER_IN,IBASIS_IN, &
 & Z_IN,IOFF_IN,IKNOT_IN,ZKNOT_IN,ZGP2VFE)

! VFE -> GP (der) (on output all values are derivatives or integrals)
ITYPE_OUT = 0
CALL SETGP2VFE(.FALSE.,KFLEV_IN,KFLEV_OUT,PETA_OUT,ITYPE_OUT,KORDER_OUT,IBASIS_OUT, &
 & Z_OUT,IOFF_OUT,IKNOT_OUT,ZKNOT_OUT,ZVFE2GP)

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,*) "PETA_IN "
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(I5,1X,300F12.7)') JLEV,PETA_IN(JLEV)
  ENDDO

  WRITE(NULOUT,*) "ZKNOT_IN "
  DO JLEV=1,IKNOT_IN
    WRITE(NULOUT,'(I5,1X,300F12.7)') JLEV,ZKNOT_IN(JLEV)
  ENDDO

  WRITE(NULOUT,*) "ZGP2VFE:: GP -> VFE (der)"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(I5,1X,300F12.7)') JLEV,(ZGP2VFE(JLEV,J),J=1,KFLEV_IN)
  ENDDO
ENDIF

CALL MINV(ZA     ,KFLEV_IN,KFLEV_IN,ZWORK,ZDET,ZEPS,0,1)
CALL MINV(ZGP2VFE,KFLEV_IN,KFLEV_IN,ZWORK,ZDET,ZEPS,0,1)

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,*) "ZGP2VFE^(-1):: GP -> VFE (der)"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(I5,1X,300F12.7)') JLEV,(ZGP2VFE(JLEV,J),J=1,KFLEV_IN)
  ENDDO

  WRITE(NULOUT,*) "ZA::MASS matrix"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(I5,1X,300F12.7)') JLEV,(ZA(JLEV,J),J=1,KFLEV_IN)
  ENDDO

  WRITE(NULOUT,*) "ZB::STIFF matrix"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(I5,1X,300F12.7)') JLEV,(ZB(JLEV,J),J=1,KFLEV_IN)
  ENDDO

  WRITE(NULOUT,*) "ZVFE2GP:: VFE -> GP (der)"
  DO JLEV=1,KFLEV_OUT
    WRITE(NULOUT,'(I5,1X,300F12.7)') JLEV,(ZVFE2GP(JLEV,J),J=1,KFLEV_IN)
  ENDDO
ENDIF

! operator
POPER = MATMUL(ZVFE2GP,MATMUL(ZA,MATMUL(ZB,ZGP2VFE)))

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  IF( KTYPE == -1 )THEN
    WRITE(NULOUT,*) "POPER::VFE integral operator"
  ELSEIF( KTYPE == 1 )THEN
    WRITE(NULOUT,*) "POPER::VFE first derivative operator"
  ELSEIF( KTYPE == 2 )THEN
    WRITE(NULOUT,*) "POPER::VFE second derivative operator"
  ENDIF
  DO JLEV=1,KFLEV_OUT
    WRITE(NULOUT,'(300F10.3)') (POPER(JLEV,J),J=1,KFLEV_IN)
  ENDDO
ENDIF

!-------------------------
! Deallocate arrays
!-------------------------

IF (ALLOCATED(ZKNOT_W)) DEALLOCATE(ZKNOT_W)
IF (ALLOCATED(ZKNOT_IN)) DEALLOCATE(ZKNOT_IN)
IF (ALLOCATED(ZKNOT_OUT)) DEALLOCATE(ZKNOT_OUT)
IF (ALLOCATED(Z_IN)) DEALLOCATE(Z_IN)
IF (ALLOCATED(Z_OUT)) DEALLOCATE(Z_OUT)
IF (ALLOCATED(Z_W)) DEALLOCATE(Z_W)
IF (ALLOCATED(ZTM_IN)) DEALLOCATE(ZTM_IN)
IF (ALLOCATED(ZTM_OUT)) DEALLOCATE(ZTM_OUT)
IF (ALLOCATED(ZTM_W)) DEALLOCATE(ZTM_W)
IF (ALLOCATED(ZWORK)) DEALLOCATE(ZWORK)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVERTFEB',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE SUVERTFEB

