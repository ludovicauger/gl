SUBROUTINE SUVERTFEB( &
  & KTYPE,KVERBOSE, &
  & KFLEV_IN,PETA_IN,KTYPE_IN,  &
  & KFLEV_OUT,PETA_OUT, &
  & PETA_TOP,PETA_BOT, &
  & KORDER_IN,KORDER_OUT, &
  & KTBC_IN,KBBC_IN,KTBC_OUT,KBBC_OUT, &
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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LOUTPUT, NPRINTLEV
USE YOMDIMV  , ONLY : NFLEVG
USE YOMCVER  , ONLY : LVFE_VDA, LVFE_APPROX
USE YOMVERT  , ONLY : YRVETA
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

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
!! INTEGER(KIND=JPIM)           :: K, II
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
REAL(KIND=JPRB) :: ZTINY, ZEPS, ZDET, ZARG, ZARG0
REAL(KIND=JPRB), ALLOCATABLE   :: ZWORK  (:)

! for operator testing
REAL(KIND=JPRB) :: ZFUN   (KFLEV_IN)
REAL(KIND=JPRB) :: ZRES   (KFLEV_OUT)
REAL(KIND=JPRB) :: ZANA   (KFLEV_OUT)

! VFE matrices
REAL(KIND=JPRB) :: ZA(KFLEV_IN,KFLEV_IN)
REAL(KIND=JPRB) :: ZB(KFLEV_IN,KFLEV_IN)

! transformation matrix GP -> VFE
REAL(KIND=JPRB) :: ZGP2VFE(KFLEV_IN ,KFLEV_IN)
! transformation matrix VFE -> GP
REAL(KIND=JPRB) :: ZVFE2GP(KFLEV_OUT,KFLEV_IN)

REAL(KIND=JPRB) :: ZDVFE(KFLEV_IN,KFLEV_IN)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suvfe_matrix.intfb.h"
#include "suvfe_cpsplines.intfb.h"
#include "suvfe_knot.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERTFEB',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------


WRITE(NULOUT,*) "----- SUVERTFEB ----------------"
IF( KTYPE == -1 )THEN
  WRITE(NULOUT,*) " VFE integral operator"
ELSEIF( KTYPE == 1 )THEN
  WRITE(NULOUT,*) " VFE first derivative operator"
ELSEIF( KTYPE == 2 )THEN
  WRITE(NULOUT,*) " VFE second derivative operator"
ELSE
  CALL ABOR1("ERROR IN SUVERTFEB: uknown operator type required ...")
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
! weighting functions
! ------------------------------------------
IBC_W     = 0                      ! number of boundary conditions
IBASIS_W  = KFLEV_IN + IBC_W       ! number of input informations
IORDER_W  = KORDER_IN              ! order of spline of weigting functions
IKNOT_W   = IBASIS_W + IORDER_W    ! size of needed know sequence 
IOFF_W    = 0                      ! offset in basis functions indexing

IF( IORDER_W < 1 )THEN
  CALL ABOR1("ERROR IN SUVERTFEB: ORDER OF SPLINE MUST BE 2 AND HIGHER ...")
ENDIF

WRITE(NULOUT,*) "weighting splines, order:",IORDER_W," number:",IBASIS_W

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
  CALL SUVFE_KNOT(2, IBASIS_IN, KORDER_IN, KFLEV_IN, YRVETA%VFE_ETAF_VDA, ZKNOT_IN )
ELSE
  CALL SUVFE_KNOT(2, IBASIS_IN, KORDER_IN, KFLEV_IN, PETA_IN, ZKNOT_IN )
ENDIF

! JV WARNING (DBG) - is PETA_IN correct at this place ???
ALLOCATE( ZKNOT_OUT(IKNOT_OUT ) )
IF( IBASIS_OUT == NFLEVG+2 .AND. KFLEV_IN == NFLEVG+2 .AND. LVFE_VDA .AND. KORDER_OUT == 4 )THEN
  CALL SUVFE_KNOT(2, IBASIS_OUT, KORDER_OUT, KFLEV_IN, YRVETA%VFE_ETAF_VDA, ZKNOT_OUT )
ELSE
  CALL SUVFE_KNOT(2, IBASIS_OUT, KORDER_OUT, KFLEV_IN, PETA_IN, ZKNOT_OUT )
ENDIF

ALLOCATE( ZKNOT_W(IKNOT_W  ) )
IF( IBASIS_W == NFLEVG+2 .AND. KFLEV_IN == NFLEVG+2 .AND. LVFE_VDA .AND. IORDER_W == 4 )THEN
  CALL SUVFE_KNOT(2, IBASIS_W, IORDER_W, KFLEV_IN, YRVETA%VFE_ETAF_VDA, ZKNOT_W )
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

!-----------------------------
! basic tests of operator quality
!-----------------------------
IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN

  ! example 1
  DO JLEV=1,KFLEV_IN
    IF( KTYPE_IN(JLEV) == 0 )THEN
      ZFUN(JLEV) = 1.0_JPRB   !value
    ELSE
      ZFUN(JLEV) = 0.0_JPRB   !derivative
    ENDIF
  ENDDO
  DO JLEV=1,KFLEV_OUT
    IF( KTYPE == -1 )THEN
      ZANA(JLEV) = PETA_OUT(JLEV)
    ELSEIF( KTYPE == 1 )THEN
      ZANA(JLEV) = 0.0_JPRB
    ELSEIF( KTYPE == 2 )THEN
      ZANA(JLEV) = 0.0_JPRB
    ENDIF
  ENDDO
  ZRES = MATMUL(POPER,ZFUN)
  WRITE(NULOUT,*) "ZRES:: OPER * 1 "
  WRITE(NULOUT,*) "VFE ANAL"
  DO JLEV=1,KFLEV_OUT
    WRITE(NULOUT,'(300F15.8)') ZRES(JLEV), ZANA(JLEV)
  ENDDO

  ! example 2
  DO JLEV=1,KFLEV_IN
    IF( KTYPE_IN(JLEV) == 0 )THEN
      ZFUN(JLEV) = 2.0_JPRB - PETA_IN(JLEV)   !value
    ELSE
      ZFUN(JLEV) = - 1.0_JPRB              !derivative
    ENDIF
  ENDDO
  DO JLEV=1,KFLEV_OUT
    IF( KTYPE == -1 )THEN
      ZANA(JLEV) = 2.0_JPRB * PETA_OUT(JLEV) -  1.0_JPRB/2.0_JPRB*PETA_OUT(JLEV)*PETA_OUT(JLEV)
    ELSEIF( KTYPE == 1 )THEN
      ZANA(JLEV) = -1.0_JPRB
    ELSEIF( KTYPE == 2 )THEN
      ZANA(JLEV) = 0.0_JPRB
    ENDIF
  ENDDO
  ZRES = MATMUL(POPER,ZFUN)
  WRITE(NULOUT,*) "ZRES:: OPER * ( 2 - eta )"
  WRITE(NULOUT,*) "KTYPE_IN ZFUN"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(I5,1X,300F15.8)') KTYPE_IN(JLEV),ZFUN(JLEV)
  ENDDO
  WRITE(NULOUT,*) "VFE ANAL"
  DO JLEV=1,KFLEV_OUT
    WRITE(NULOUT,'(300F15.8)') ZRES(JLEV),ZANA(JLEV)
  ENDDO

  IF( KVERBOSE == 2)THEN
    ZDVFE = MATMUL(ZA,MATMUL(ZB,ZGP2VFE))
    CALL DATA_FOR_PLOTTING(KFLEV_IN, PETA_IN, KTYPE_IN, &
     & KORDER_OUT, IBASIS_OUT, IOFF_OUT,  Z_OUT, &
     & IKNOT_OUT, ZKNOT_OUT,ZGP2VFE,ZDVFE,ZFUN)
  ENDIF

  ! example 3
  DO JLEV=1,KFLEV_IN
    IF( KTYPE_IN(JLEV) == 0 )THEN
      ZFUN(JLEV) = 2.0_JPRB*PETA_IN(JLEV)*PETA_IN(JLEV) !value
    ELSE
      ZFUN(JLEV) = 4.0_JPRB*PETA_IN(JLEV)            !derivative
    ENDIF
  ENDDO
  DO JLEV=1,KFLEV_OUT
    IF( KTYPE == -1 )THEN
      ZANA(JLEV) = (2.0_JPRB/3.0_JPRB)*PETA_OUT(JLEV)*PETA_OUT(JLEV)*PETA_OUT(JLEV)
    ELSEIF( KTYPE == 1 )THEN
      ZANA(JLEV) = 4.0_JPRB*PETA_OUT(JLEV)
    ELSEIF( KTYPE == 2 )THEN
      ZANA(JLEV) = 4.0_JPRB
    ENDIF
  ENDDO
  ZRES = MATMUL(POPER,ZFUN)
  WRITE(NULOUT,*) "ZRES:: OPER * (2 * eta * eta)"
  WRITE(NULOUT,*) "VFE ANAL"
  DO JLEV=1,KFLEV_OUT
    WRITE(NULOUT,'(300F15.8)') ZRES(JLEV),ZANA(JLEV)
  ENDDO

  ! example 4
  DO JLEV=1,KFLEV_IN
    ZARG = 2.0_JPRB*RPI*PETA_IN(JLEV)
    IF( KTYPE_IN(JLEV) == 0 )THEN
      ZFUN(JLEV) = 2.0_JPRB*SIN(ZARG)
    ELSE
      ZFUN(JLEV) = 4.0_JPRB*RPI*COS(ZARG)
    ENDIF
  ENDDO
  DO JLEV=1,KFLEV_OUT
    ZARG = 2.0_JPRB*RPI*PETA_OUT(JLEV)
    IF( KTYPE == -1 )THEN
      ZARG0 = 2.0_JPRB*RPI*PETA_TOP
      !!old ZANA(JLEV) = - COS(ZARG)/RPI - ( - COS(ZARG0)/RPI )
      ZANA(JLEV) = (COS(ZARG0)-COS(ZARG))/RPI
    ELSEIF( KTYPE == 1 )THEN
      ZANA(JLEV) = 4.0_JPRB*RPI*COS(ZARG)
    ELSEIF( KTYPE == 2 )THEN
      ZANA(JLEV) = - 8.0_JPRB*RPI*RPI*SIN(ZARG)
    ENDIF
  ENDDO
  ZRES = MATMUL(POPER,ZFUN)
  WRITE(NULOUT,*) "ZRES:: OPER * (2 * sin( 2*pi*eta ) )"
  WRITE(NULOUT,*) "VFE ANAL"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(300F15.10)') ZFUN(JLEV)
  ENDDO
  DO JLEV=1,KFLEV_OUT
    WRITE(NULOUT,'(300F15.10)') ZRES(JLEV),ZANA(JLEV)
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
IF (LHOOK) CALL DR_HOOK('SUVERTFEB',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE SUVERTFEB

! ======================================================================================================
! ======================================================================================================

!     ------------------------------------------------------------------
!     Additional subroutines and functions: MULPOL, IPOL, EVPOL, DPOL,
!      GLOBAL2LOCAL, SETTM, SAMPLE_VALUE, SETGP2VFE, DATA_FOR_PLOTTING
!     ------------------------------------------------------------------

!----------------------------------
! multiplication of two polynomials
!----------------------------------
! c(t) = a(t)*b(t)
! input:
! a(t) = sum_(i,1,m) a_i t^(i-1)
! b(t) = sum_(i,1,n) b_i t^(i-1)
! output:
! c(t) = sum_(i,1,n+m-1) c_i t^(i-1)
!-----------------------------------
SUBROUTINE MULPOL(KM,PA,KN,PB,KNP,PC)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! input
INTEGER(KIND=JPIM),INTENT(IN)           :: KM
REAL   (KIND=JPRB),INTENT(IN)           :: PA(0:KM-1)
INTEGER(KIND=JPIM),INTENT(IN)           :: KN
REAL   (KIND=JPRB),INTENT(IN)           :: PB(0:KN-1)
INTEGER(KIND=JPIM),INTENT(IN)           :: KNP
! output
REAL   (KIND=JPRB),INTENT(OUT)          :: PC(0:KNP-1)

! local vars
INTEGER(KIND=JPIM)           :: JI, JJ
INTEGER(KIND=JPIM)           :: IN, IM, INP, IK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MULPOL',0,ZHOOK_HANDLE)

! having indexes from 0 is easier to code
! that's only reason why I did that

IM  = KM-1
IN  = KN-1
INP = KNP-1

! general convolution
DO JI=0,INP
  PC(JI) = 0.0_JPRB
  DO JJ=0,JI
    IK = JI-JJ
    IF( JJ <= IM .AND. IK <= IN )THEN
      PC(JI) = PC(JI) + PA(JJ)*PB(IK)
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('MULPOL',1,ZHOOK_HANDLE)
END SUBROUTINE MULPOL


!------------------------
! integrate polynomial
! PIP(t) = PC +  int_(0,t) P(t') dt'
! PC - additive constant
!------------------------
SUBROUTINE IPOL(KN,P,PC,KNI,PIP)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN    ,ONLY : NULOUT
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! input:
INTEGER(KIND=JPIM),INTENT(IN)  :: KN
REAL   (KIND=JPRB),INTENT(IN)  :: P(KN)
REAL   (KIND=JPRB),INTENT(IN)  :: PC
INTEGER(KIND=JPIM),INTENT(IN)  :: KNI

! output:
REAL   (KIND=JPRB),INTENT(OUT) :: PIP(KNI)

! aux
INTEGER(KIND=JPIM) :: JI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IPOL',0,ZHOOK_HANDLE)

IF( KNI /= (KN+1) )THEN
  WRITE(NULOUT,*) "(ERROR) IPOL DIM OF PIP IS:",KNI," BUT SHALL BE:",KN+1
ENDIF

! additive constant 
PIP(1) = PC
DO JI=2,KN+1
  PIP(JI) = P(JI-1)/REAL(JI-1,JPRB)
ENDDO

IF (LHOOK) CALL DR_HOOK('IPOL',1,ZHOOK_HANDLE)
END SUBROUTINE IPOL


! ----------------------------------
! evaluate polynomial at given value
! EVPOL = sum_{i,1,N} POL(i) PX^{i-1}
! ----------------------------------
FUNCTION EVPOL(KN,P,PX)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

REAL   (KIND=JPRB) :: EVPOL

! input:
INTEGER(KIND=JPIM),INTENT(IN) :: KN
REAL   (KIND=JPRB),INTENT(IN) :: P(KN)
REAL   (KIND=JPRB),INTENT(IN) :: PX

! aux
REAL   (KIND=JPRB) :: ZB(KN)
INTEGER(KIND=JPIM) :: JI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EVPOL',0,ZHOOK_HANDLE)

! Horner's method of evaluation

! ZZ = 1.0_JPRB
! ZP = 0.0_JPRB
! DO JI=1,KN
!   ZP = ZP + ZZ*P(JI)
!   ZZ = ZZ*PX
! ENDDO

ZB(KN) = P(KN)
DO JI=KN-1,1,-1
  ZB(JI) = P(JI) + PX*ZB(JI+1)
ENDDO

EVPOL = ZB(1)

IF (LHOOK) CALL DR_HOOK('EVPOL',1,ZHOOK_HANDLE)
END FUNCTION EVPOL


!------------------------
! derivate polynomial
! PDP(t) = dP/dt
!------------------------
SUBROUTINE DPOL(KN,P,KND,PDP)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN    ,ONLY : NULOUT
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! input:
INTEGER(KIND=JPIM),INTENT(IN)  :: KN
REAL   (KIND=JPRB),INTENT(IN)  :: P(KN)
INTEGER(KIND=JPIM),INTENT(IN)  :: KND

! output:
REAL   (KIND=JPRB),INTENT(OUT) :: PDP(KN-1)

! aux
INTEGER(KIND=JPIM) :: JI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('DPOL',0,ZHOOK_HANDLE)

IF( KND /= (KN-1) )THEN
  WRITE(NULOUT,*) "(ERROR) DPOL DIM OF PDP IS:",KND," BUT SHALL BE:",KN-1 
ENDIF

DO JI=1,KN-1
  PDP(JI) = P(JI+1)*REAL(JI,JPRB)
ENDDO

IF (LHOOK) CALL DR_HOOK('DPOL',1,ZHOOK_HANDLE)
END SUBROUTINE DPOL


!-------------------------------------------
! global to local coordinate transformation:
! p(x) in <xmin;xmax) -> p(t) in <0,1)
! 
! t = (x - xmin)/(xmax - xmin)
!
! IN:
!  pxmin
!  pxmax
!  korder
!  pol_x
!
! OUT:
!  pol_t
!-------------------------------------------
SUBROUTINE GLOBAL2LOCAL(KORDER,PTM,PXMIN,PXMAX,POLX,POLT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

! input:
INTEGER(KIND=JPIM),INTENT(IN)  :: KORDER
REAL   (KIND=JPRB),INTENT(IN)  :: PTM(KORDER,KORDER)
REAL   (KIND=JPRB),INTENT(IN)  :: PXMIN
REAL   (KIND=JPRB),INTENT(IN)  :: PXMAX
REAL   (KIND=JPRB),INTENT(IN)  :: POLX(KORDER)
! output:
REAL   (KIND=JPRB),INTENT(OUT) :: POLT(KORDER)

REAL   (KIND=JPRB) :: ZT, ZX
REAL   (KIND=JPRB) :: ZSAMPLE(KORDER)
INTEGER(KIND=JPIM) :: JI

REAL(KIND=JPRB) :: EVPOL
REAL(KIND=JPRB) :: SAMPLE_VALUE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GLOBAL2LOCAL',0,ZHOOK_HANDLE)

!-------------------------
DO JI = 1, KORDER
  ZT         = SAMPLE_VALUE(KORDER,JI)
  ZX         = PXMIN + ZT*(PXMAX-PXMIN)
  ZSAMPLE(JI)= EVPOL(KORDER,POLX,ZX)
ENDDO
POLT = MATMUL(PTM,ZSAMPLE)

IF (LHOOK) CALL DR_HOOK('GLOBAL2LOCAL',1,ZHOOK_HANDLE)
END SUBROUTINE GLOBAL2LOCAL


!-------------------------
! setup transform matrix
! in : korder  - dimension of PTM
! out: ptm     - transformation matrix
!-------------------------
SUBROUTINE SETTM(KORDER,PTM)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  :: KORDER
REAL(KIND=JPRB),INTENT(OUT)    :: PTM(KORDER,KORDER)

INTEGER(KIND=JPIM) :: JI,JJ
REAL   (KIND=JPRB) :: ZWORK(2*(KORDER+3))
REAL   (KIND=JPRB) :: ZT, ZDET, ZEPS
REAL   (KIND=JPRB) :: SAMPLE_VALUE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SETTM',0,ZHOOK_HANDLE)

ZEPS  = 10.0_JPRB*TINY(1.0_JPRB)

DO JI = 1, KORDER
  ZT = SAMPLE_VALUE(KORDER,JI)
  PTM(JI,1) = 1.0_JPRB
  DO JJ=2,KORDER
    PTM(JI,JJ) = ZT*PTM(JI,JJ-1)
  ENDDO
ENDDO
CALL MINV(PTM,KORDER,KORDER,ZWORK,ZDET,ZEPS,0,1)

IF (LHOOK) CALL DR_HOOK('SETTM',1,ZHOOK_HANDLE)
END SUBROUTINE SETTM


!--------------------------------
! sample valued in interval <0,1)
!--------------------------------
FUNCTION SAMPLE_VALUE(KN,KI) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

REAL    (KIND=JPRB) :: SAMPLE_VALUE
INTEGER (KIND=JPIM),INTENT(IN)  :: KN,KI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SAMPLE_VALUE',0,ZHOOK_HANDLE)

SAMPLE_VALUE = REAL(KI-1,JPRB)/REAL(KN-1,JPRB)

IF (LHOOK) CALL DR_HOOK('SAMPLE_VALUE',1,ZHOOK_HANDLE)
END FUNCTION SAMPLE_VALUE


!----------------------------------
! set GP to VFE (or back)
!----------------------------------
SUBROUTINE SETGP2VFE(LDAPPROX,KIN,KOUT,PETA,KTYPE,KORDER,KBASIS,PSPLINE,KOFF,KKNOT,PKNOT,PMTF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT

IMPLICIT NONE

! PMTF(M,N) - transformation matrix 
!     - transforms from KIN dimensional space into KOUT dimensional space 

LOGICAL,INTENT(IN)              :: LDAPPROX                         ! if function is interpolated or approximated
INTEGER(KIND=JPIM),INTENT(IN)   :: KIN                              ! dimension of input
INTEGER(KIND=JPIM),INTENT(IN)   :: KOUT                             ! dimension of output
REAL(KIND=JPRB),INTENT(IN)      :: PETA (KOUT)                      ! eta locations of output points
INTEGER(KIND=JPIM),INTENT(IN)   :: KTYPE(KOUT)                      ! KTYPE=0 value, KTYPE=1 derivative 
INTEGER(KIND=JPIM),INTENT(IN)   :: KORDER                           ! order of basis being evaluated in order
                                                                    ! to define PMTF
INTEGER(KIND=JPIM),INTENT(IN)   :: KBASIS                           ! number of basis functions of PSPLINE array
REAL(KIND=JPRB),INTENT(IN)      :: PSPLINE(KBASIS,KORDER,KORDER)    ! spline coefficients on local coordinates
INTEGER(KIND=JPIM),INTENT(IN)   :: KOFF                             ! index of first non-zero function in PSPLINE
INTEGER(KIND=JPIM),INTENT(IN)   :: KKNOT                            ! dimension of knot vector
REAL(KIND=JPRB),INTENT(IN)      :: PKNOT(KKNOT)                     ! knot vector
REAL(KIND=JPRB),INTENT(OUT)     :: PMTF(KOUT,KIN)                   ! transformation matrix

! local variables
INTEGER(KIND=JPIM)  :: JR,JC,JI
INTEGER(KIND=JPIM)  :: IK,IMIN,IMAX,ISEG,IFRST,ILAST
REAL(KIND=JPRB)     :: ZTT, ZSZ
REAL(KIND=JPRB)     :: ZPOL_DER(KORDER-1)
REAL(KIND=JPRB)     :: ZHOOK_HANDLE

! external
REAL(KIND=JPRB) :: EVPOL

IF (LHOOK) CALL DR_HOOK('SETGP2VFE',0,ZHOOK_HANDLE)

! index offset
IFRST =   1+KOFF
ILAST = KIN+KOFF

! initialize matrix
PMTF   = 0.0_JPRB

DO JR=1,KOUT

  !
  ! find in which interval of knots is eta_full(i)
  ! interval is:
  ! t(k) < eta_full(ii) < t(k+1)
  !
  IK = -1
  DO JI=1,KKNOT-1
    ZSZ = ABS(PKNOT(JI+1)-PKNOT(JI)) 
    IF( ZSZ > TINY(1.0_JPRB) )THEN
      IF( (PETA(JR) >= PKNOT(JI)) .AND. (PETA(JR) <= PKNOT(JI+1)) )THEN
        IK = JI
      ENDIF
    ENDIF
  ENDDO
  IF( IK == -1 )THEN
    WRITE(NULOUT,*) "(E) ERROR IN SETGP2VFE. ETA NOT FOUND WITHIN KNOTS"
    CALL  EXIT(-1)
  ENDIF

  !-----
  ! minimum and maximum basis functions above interval
  ! take care to index only basis functions i=IFRST,ILAST
  !-----
  IMIN = MAX(IFRST     ,IK + 1 - KORDER)
  IMAX = MIN(ILAST     ,IK + 1 - 1     )

  ! local coordinate above interval
  ZSZ = PKNOT(IK+1) - PKNOT(IK)
  ZTT = ( PETA(JR) - PKNOT(IK) )/ZSZ

  IF( KTYPE(JR) == 0 )THEN

    IF( LDAPPROX )THEN
      DO JC=IMIN,IMAX
        IF( JR == (JC-KOFF) )THEN
          PMTF(JR,JC-KOFF) = 1.0_JPRB
        ENDIF
      ENDDO
    ELSE
      ! evaluate all functions above this interval 
      ! and put them at the same row JR
      DO JC=IMIN,IMAX
        ISEG = IK + 1 - JC
        PMTF(JR,JC-KOFF) = EVPOL(KORDER,PSPLINE(JC,ISEG,:),ZTT)
      ENDDO
    ENDIF

  ELSEIF( KTYPE(JR) == 1 )THEN

    ! in the case that the derivative is prescribed this part of the code is valid
    ! DERIVATIVE
    DO JC=IMIN,IMAX
      ISEG = IK + 1 - JC 
      ZPOL_DER = 0.0_JPRB
      CALL DPOL(KORDER,PSPLINE(JC,ISEG,:),KORDER-1,ZPOL_DER)      
      PMTF(JR,JC-KOFF) = EVPOL(KORDER-1,ZPOL_DER,ZTT)/ZSZ
    ENDDO

  ELSE

    CALL ABOR1("ERROR: UNDEFINED KTYPE IN SETGP2VFE")

  ENDIF

ENDDO ! JR

IF (LHOOK) CALL DR_HOOK('SETGP2VFE',1,ZHOOK_HANDLE)
END SUBROUTINE SETGP2VFE


SUBROUTINE DATA_FOR_PLOTTING(KN, PETA, KTYPE, KORDER, KBASIS, KOFF, PZ, KKNOT, PKNOT, PGP2VFE, PDVFE, PFUN)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  :: KN
REAL(KIND=JPRB),INTENT(IN)     :: PETA(KN)
INTEGER(KIND=JPIM),INTENT(IN)  :: KTYPE(KN)
INTEGER(KIND=JPIM),INTENT(IN)  :: KORDER
INTEGER(KIND=JPIM),INTENT(IN)  :: KBASIS
INTEGER(KIND=JPIM),INTENT(IN)  :: KOFF
REAL(KIND=JPRB),INTENT(IN)     :: PZ(KBASIS,KORDER,KORDER)
INTEGER(KIND=JPIM),INTENT(IN)  :: KKNOT
REAL(KIND=JPRB),INTENT(IN)     :: PKNOT(KKNOT)
REAL(KIND=JPRB),INTENT(IN)     :: PGP2VFE(KN,KN)
REAL(KIND=JPRB),INTENT(IN)     :: PDVFE(KN,KN)
REAL(KIND=JPRB),INTENT(IN)     :: PFUN(KN)

REAL(KIND=JPRB)    :: ZC_ETA(KN)
REAL(KIND=JPRB)    :: ZC_FUN(KN)
REAL(KIND=JPRB)    :: ZTT, ZETA, ZSUM, ZDSUM, ZDK
REAL(KIND=JPRB)    :: ZZ  (KKNOT,KBASIS,0:50)
REAL(KIND=JPRB)    :: ZDER(KKNOT,KBASIS,0:50)
REAL(KIND=JPRB)    :: ZDPOL(KORDER-1),ZPOL(KORDER)
REAL(KIND=JPRB)    :: ZXX(KN)
INTEGER(KIND=JPIM) :: IBAS,IK
INTEGER(KIND=JPIM) :: JI, JIC, JISEG, JK, ICR, ICG, ICB
INTEGER(KIND=JPIM) :: IUL1,IUL2
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

! external
REAL(KIND=JPRB) :: EVPOL

IF (LHOOK) CALL DR_HOOK('DATA_FOR_PLOTTING',0,ZHOOK_HANDLE)

! logical units for files
IUL1=20
IUL2=21

! compute VFE coefficients (control points)
DO JI=1,KN
  IF( KTYPE(JI) == 1 )THEN
    ZXX(JI) = 1.0_JPRB
  ELSE
    ZXX(JI) = PETA(JI)
  ENDIF
ENDDO
ZC_ETA = MATMUL(PGP2VFE, ZXX)
ZC_FUN = MATMUL(PDVFE  , PFUN)

OPEN( IUL1 , file="function.dat", status="new" )
DO JI=1,KN
  WRITE(IUL1,'(2F15.6)') PETA(JI), PFUN(JI)
ENDDO
CLOSE( IUL1 )

OPEN( IUL1 , file="control_points.dat", status="new" )
DO JI=1,KN
  WRITE(IUL1,'(2F15.6)') ZC_ETA(JI), ZC_FUN(JI)
ENDDO
CLOSE( IUL1 )

OPEN( IUL1 , file="knots.dat", status="new" )
DO JI=1,KKNOT
  WRITE(IUL1,'(2F15.6)') PKNOT(JI), 0.05_JPRB
ENDDO
CLOSE( IUL1 )

OPEN( IUL1 , file="full_levels.dat", status="new" )
DO JI=1,KN
  WRITE(IUL1,'(2F15.6)') PETA(JI), 0.0_JPRB
ENDDO
CLOSE( IUL1 )

! loop over basis function
ZZ   = 0.0_JPRB
ZDER = 0.0_JPRB
OPEN( IUL1 , file="basis_in.dat", status="new" )
OPEN( IUL2 , file="basis_der_in.dat", status="new" )
DO JIC=1,KN
   
  IBAS = JIC + KOFF

  ICR = NINT( REAL(JIC,JPRB) * 255.0_JPRB/REAL(KBASIS,JPRB) )
  ICG = 150 
  ICB = 255 - ICR

  ! loop over segments of given function
  DO JISEG=1,KORDER

    ! interval knot(k), knot(k+1)
    IK = JISEG + IBAS -1 

    ! sample each function with 50 points
    ! and scale by VFE coefficient
    WRITE(IUL1,'(''> -W3/'',I3.3,''/'',I3.3,''/'',I3.3)') ICR, ICG, ICB 
    WRITE(IUL2,'(''> -W1/'',I3.3,''/'',I3.3,''/'',I3.3)') ICR, ICG, ICB 

    ZDPOL = 0.0_JPRB
    ZPOL  = 0.0_JPRB
    ZDK   = PKNOT(IK+1)-PKNOT(IK)

    IF( ABS( ZDK ) > TINY(1.0_JPRB) )THEN
      ZPOL  = PZ(IBAS,JISEG,1:KORDER)
      CALL DPOL(KORDER,ZPOL,KORDER-1,ZDPOL)      
      ZDPOL = ZDPOL / ZDK
    ELSE
      ZPOL  = 0.0_JPRB
      ZDPOL = 0.0_JPRB
    ENDIF

    DO JI=0,50
      ZTT    = REAL(JI,JPRB)/50.0_JPRB
      ZETA   = PKNOT(IK) + ZTT * ZDK
      ZZ  (IK,JIC,JI) = EVPOL(KORDER  ,ZPOL ,ZTT)
      ZDER(IK,JIC,JI) = EVPOL(KORDER-1,ZDPOL,ZTT)

      ! scale by coefficient
      ZZ  (IK,JIC,JI) = ZZ  (IK,JIC,JI) * ZC_FUN(JIC)
      ZDER(IK,JIC,JI) = ZDER(IK,JIC,JI) * ZC_FUN(JIC)

      WRITE(IUL1,'(2F15.6)') ZETA, ZZ(IK,JIC,JI)
      WRITE(IUL2,'(2F15.6)') ZETA, ZDER(IK,JIC,JI)
    ENDDO

  ENDDO
ENDDO
CLOSE( IUL1 )
CLOSE( IUL2 )

OPEN( IUL1 , file="spline_in.dat", status="new" )
OPEN( IUL2 , file="spline_der_in.dat", status="new" )
DO JK=1,KKNOT-1
  DO JI=0,50
    ZTT = REAL(JI,JPRB)/50.0_JPRB
    ZETA = PKNOT(JK) + ZTT * (PKNOT(JK+1)-PKNOT(JK))
    ZSUM = 0.0_JPRB
    ZDSUM = 0.0_JPRB
    DO JIC=1,KN
      ZSUM = ZSUM + ZZ(JK,JIC,JI)
      ZDSUM = ZDSUM + ZDER(JK,JIC,JI)
    ENDDO
    WRITE(IUL1,'(2F15.6)') ZETA, ZSUM
    WRITE(IUL2,'(2F15.6)') ZETA, ZDSUM
  ENDDO
ENDDO
CLOSE( IUL1 )
CLOSE( IUL2 )

IF (LHOOK) CALL DR_HOOK('DATA_FOR_PLOTTING',1,ZHOOK_HANDLE)
END SUBROUTINE DATA_FOR_PLOTTING
