SUBROUTINE SUVERTFEB(&
  & YDVETA,YDDIMV,YDVFE,&
  & CDTAG,LDCOMP,LDINT_FROM_SURF, LDVDA, LDFIX_ORDER,&
  & KTYPE,KFLEV_IN,PETA_IN,KTYPE_IN,&
  & KFLEV_OUT,PETA_OUT,KTYPE_OUT,&
  & KTBC_IN,KBBC_IN,KTBC_OUT,KBBC_OUT,&
  & POPER)

!**** *SUVERTFEB*  - define VFE vertical operator (B-splines)

!**   Interface.
!     ----------

!     *CALL* SUVERTFEB

!     Explicit arguments :
!     --------------------
!      * INPUT:
!        CDTAG                     : name of the operator
!        LDCOMP                    : back compatibility
!        LDINT_FROM_SURF           : integral calculated from surface/top
!        LDVDA                     : T - variation diminishing operator
!                                  : F - classic finite element scheme
!        LDFIX_ORDER               : fix order / fixed knots
!        KTYPE                     : TYPE OF OPERATOR:
!                                    KTYPE = -1 INTEGRAL OPERATOR
!                                    KTYPE =  1 FIRTS  ORDER DERIVATIVE OPERATOR
!                                    KTYPE =  2 SECOND ORDER DERIVATIVE OPERATOR
!        KFLEV_IN                  : NUMBER OF INPUT LEVELS OF OPERATOR
!        PETA_IN                   : VALUES OF INPUT ETA LEVELS
!        KTYPE_IN                  : 0 = value , 1=derivative
!        KFLEV_OUT                 : NUMBER OF OUTPUT LEVELS OF OPERATOR
!        PETA_OUT                  : VALUES OF OUTPUT ETA LEVELS
!        KTYPE_OUT                 : 0 = value , 1=derivative, 2=second derivative
!        KTBC_IN                   : TOP BOUNDARY TYPE CONDITION OF INPUT VECTOR
!        KBBC_IN                   : BOTTOM BOUNDARY TYPE CONDITION OF INPUT VECTOR
!        KTBC_OUT                  : TOP BOUNDARY TYPE CONDITION OF OUTPUT VECTOR
!        KBBC_OUT                  : BOTTOM BOUNDARY TYPE CONDITION OF OUTPUT VECTOR

!        Additional info about KTBC_IN to KBBC_OUT:
!        K[TBC|BBC]_[IN|OUT] =  1  -  value of function at relevant point is zero
!                            =  2  -  value of derivative at relevant point is zero
!                            =  0  -  no boundary condition assumed

!      * OUTPUT:
!        POPER                     : VFE OPERATOR (ACCORDING KTYPE)

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        LACE/SHMU/ZAMGLADIN-NH documentation.

!     Author.
!     -------
!        Jozef Vivoda, SHMU/LACE 
!        Original : 2010-09

!     Modifications.
!     --------------
!      K. Yessad (July 2014): Move some variables.
!      J. Vivoda and P. Smolikova (Sep 2017): new options for VFE-NH
!     ------------------------------------------------------------------

USE YOMVERT  , ONLY : TVETA, TVFE
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVER  , ONLY : LVFE_APPROX, LVFE_VERBOSE
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : LOUTPUT, NPRINTLEV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVETA), INTENT(INOUT)     :: YDVETA
TYPE(TDIMV), INTENT(INOUT)     :: YDDIMV
TYPE(TVFE) , INTENT(INOUT)     :: YDVFE
CHARACTER(LEN=15),INTENT(IN)   :: CDTAG
LOGICAL, INTENT(IN)            :: LDCOMP
LOGICAL, INTENT(IN)            :: LDINT_FROM_SURF
LOGICAL, INTENT(IN)            :: LDVDA
LOGICAL, INTENT(IN)            :: LDFIX_ORDER
INTEGER(KIND=JPIM), INTENT(IN) :: KTYPE
INTEGER(KIND=JPIM), INTENT(IN) :: KFLEV_IN
REAL   (KIND=JPRB), INTENT(IN) :: PETA_IN(KFLEV_IN)
INTEGER(KIND=JPIM), INTENT(IN) :: KTYPE_IN(KFLEV_IN)
INTEGER(KIND=JPIM), INTENT(IN) :: KFLEV_OUT
REAL   (KIND=JPRB), INTENT(IN) :: PETA_OUT(KFLEV_OUT)
INTEGER(KIND=JPIM), INTENT(IN) :: KTYPE_OUT(KFLEV_OUT)
INTEGER(KIND=JPIM), INTENT(IN) :: KTBC_IN(2)
INTEGER(KIND=JPIM), INTENT(IN) :: KBBC_IN(2)
INTEGER(KIND=JPIM), INTENT(IN) :: KTBC_OUT(2)
INTEGER(KIND=JPIM), INTENT(IN) :: KBBC_OUT(2)
REAL   (KIND=JPRB), INTENT(OUT):: POPER(KFLEV_OUT,KFLEV_IN)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM)           :: JLEV, IJ
INTEGER(KIND=JPIM)           :: IORDER_IN, IORDER_OUT, IORDER_W
INTEGER(KIND=JPIM)           :: IBASIS_IN, IBASIS_OUT, IBASIS_W
INTEGER(KIND=JPIM)           :: IKNOT_IN , IKNOT_OUT , IKNOT_W
INTEGER(KIND=JPIM)           :: IOFF_IN  , IOFF_OUT  , IOFF_W
INTEGER(KIND=JPIM)           :: INTERNALS_IN, INTERNALS_OUT, INTERNALS_W
INTEGER(KIND=JPIM)           :: ITBC_W(2), IBBC_W(2)

!-------
! Z_IN(I,J) - I - i-th spline, J - j-th segment, k-th coefficient
!    - linear spline (i-th spline on j-th segment)
!    Spline_(i,j) = Z_IN(I,J,1) + Z_IN(I,J,2)*t 
!    - cubic spline 
!    Spline_(i,j) = Z_IN(I,J,1) + Z_IN(I,J,2)*t + Z_IN(I,J,3)*t*t + Z_IN(I,J,4)*t*t*t
!-------

! knots sequences
REAL(KIND=JPRB), ALLOCATABLE :: ZKNOT_IN  (:)
REAL(KIND=JPRB), ALLOCATABLE :: ZKNOT_OUT (:)
REAL(KIND=JPRB), ALLOCATABLE :: ZKNOT_W   (:)

! position of maximas of splines
REAL(KIND=JPRB), ALLOCATABLE :: Z_IN_ETAMAX  (:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_OUT_ETAMAX (:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_W_ETAMAX   (:)

! spline coefficients
REAL(KIND=JPRB), ALLOCATABLE :: Z_IN (:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_OUT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_W  (:,:,:)

! local interval coordinate transformation matrices
REAL(KIND=JPRB), ALLOCATABLE :: ZTM_IN (:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTM_OUT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTM_W  (:,:)

! aux.
REAL(KIND=JPRB) :: ZDIFF

! VFE matrices
REAL(KIND=JPRB) :: ZA(KFLEV_IN,KFLEV_IN)
REAL(KIND=JPRB) :: ZB(KFLEV_IN,KFLEV_IN)
REAL(KIND=JPRB) :: ZAO(KFLEV_IN,KFLEV_IN)

! transformation matrix GP -> VFE
REAL(KIND=JPRB) :: ZGP2VFE(KFLEV_IN ,KFLEV_IN)

! transformation matrix VFE -> GP
REAL(KIND=JPRB) :: ZVFE2GP(KFLEV_OUT,KFLEV_IN)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suvfe_matrix.intfb.h"
#include "suvfe_cpsplines.intfb.h"
#include "suvfe_knot.intfb.h"
#include "suvfe_implicitbc.intfb.h"
#include "suvfe_oper_setup.intfb.h"
#include "suvfe_testoper.intfb.h"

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

! ------------------------------------------
! input basis functions setup
! ------------------------------------------
CALL SUVFE_OPER_SETUP(LDFIX_ORDER, KTBC_IN, KBBC_IN, KFLEV_IN, &
 & IORDER_IN, IBASIS_IN, INTERNALS_IN, IOFF_IN, IKNOT_IN )

! ------------------------------------------
! output basis functions 
! ------------------------------------------
CALL SUVFE_OPER_SETUP(LDFIX_ORDER, KTBC_OUT, KBBC_OUT, KFLEV_IN, &
 & IORDER_OUT, IBASIS_OUT, INTERNALS_OUT, IOFF_OUT, IKNOT_OUT )

! ------------------------------------------
! weighting functions (this is important for control of laplacian eigenvalues)
! ------------------------------------------
IF( LDFIX_ORDER .AND. .NOT.LDCOMP )THEN

  ! zero TBC for weighting function
  ITBC_W(1) = 1
  ITBC_W(2) = 0

  ! zero BBC for weighting function
  IBBC_W(1) = 1
  IBBC_W(2) = 0

  CALL SUVFE_OPER_SETUP(LDFIX_ORDER, ITBC_W, IBBC_W, KFLEV_IN, &
   & IORDER_W, IBASIS_W, INTERNALS_W, IOFF_W, IKNOT_W )

ELSE

  IORDER_W      = IORDER_OUT
  IBASIS_W      = IBASIS_OUT
  INTERNALS_W   = INTERNALS_OUT
  IKNOT_W       = IKNOT_OUT
  IBBC_W        = KBBC_OUT
  ITBC_W        = KTBC_OUT
  IOFF_W        = IOFF_OUT

ENDIF

!-------------------------
! transformation matrices (for coordinate transformations):
! this is done to minimize rounding errors
! during polynomial multiplications and other operations.
! If we perform operation on any polynomial above given 
! interval we always transform polynomial to be expressed
! in coordinate t=<0,1> on given interval.
!-------------------------
ALLOCATE( ZTM_IN(IORDER_IN,IORDER_IN) )
CALL SETTM(IORDER_IN,ZTM_IN)

ALLOCATE( ZTM_OUT(IORDER_OUT,IORDER_OUT) )
CALL SETTM(IORDER_OUT,ZTM_OUT)

ALLOCATE( ZTM_W(IORDER_W,IORDER_W) )
CALL SETTM(IORDER_W,ZTM_W)

!------------------------------------
!  compute knots
!------------------------------------
ALLOCATE( ZKNOT_IN (IKNOT_IN ) )
ALLOCATE( ZKNOT_OUT(IKNOT_OUT) )
ALLOCATE( ZKNOT_W  (IKNOT_W  ) )

CALL SUVFE_KNOT(YDVFE,LDFIX_ORDER, KTBC_IN, KBBC_IN, IBASIS_IN, IORDER_IN, &
 & KFLEV_IN, PETA_IN, ZKNOT_IN)

CALL SUVFE_KNOT(YDVFE,LDFIX_ORDER, KTBC_OUT, KBBC_OUT, IBASIS_OUT, IORDER_OUT, &
 & KFLEV_IN, PETA_IN, ZKNOT_OUT)

CALL SUVFE_KNOT(YDVFE,LDFIX_ORDER, ITBC_W, IBBC_W, IBASIS_W, IORDER_W, &
 & KFLEV_IN, PETA_IN, ZKNOT_W  )

!-------------------------
! compute basis functions
!-------------------------
ALLOCATE( Z_IN    (IBASIS_IN ,IORDER_IN ,IORDER_IN ))
ALLOCATE( Z_OUT   (IBASIS_OUT,IORDER_OUT,IORDER_OUT))
ALLOCATE( Z_W     (IBASIS_W  ,IORDER_W  ,IORDER_W  ))

IF (LVFE_VERBOSE.AND.LOUTPUT.AND.NPRINTLEV >= 2) THEN
  WRITE(NULOUT,*) "SHAPE Z_W  :",SHAPE(Z_W  )
  WRITE(NULOUT,*) "SHAPE Z_IN :",SHAPE(Z_IN )
  WRITE(NULOUT,*) "SHAPE Z_OUT:",SHAPE(Z_OUT)
ENDIF

ALLOCATE( Z_IN_ETAMAX (IBASIS_IN ))
ALLOCATE( Z_OUT_ETAMAX(IBASIS_OUT))
ALLOCATE( Z_W_ETAMAX  (IBASIS_W)  )

CALL SUVFE_CPSPLINES(IORDER_IN ,IBASIS_IN ,ZTM_IN ,ZKNOT_IN ,Z_IN ,Z_IN_ETAMAX)
CALL SUVFE_CPSPLINES(IORDER_OUT,IBASIS_OUT,ZTM_OUT,ZKNOT_OUT,Z_OUT,Z_OUT_ETAMAX)
CALL SUVFE_CPSPLINES(IORDER_W  ,IBASIS_W  ,ZTM_W  ,ZKNOT_W  ,Z_W  ,Z_W_ETAMAX)

!-------------------------
! boundary conditions involvement
!-------------------------
CALL SUVFE_IMPLICITBC(KTBC_IN, KBBC_IN, IORDER_IN, IBASIS_IN, Z_IN)
CALL SUVFE_IMPLICITBC(KTBC_OUT,KBBC_OUT,IORDER_OUT,IBASIS_OUT,Z_OUT)
CALL SUVFE_IMPLICITBC(ITBC_W,  IBBC_W,  IORDER_W,  IBASIS_W,  Z_W)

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
IF( .NOT.LDVDA )THEN
  CALL SUVFE_MATRIX(LDINT_FROM_SURF,0, &
   & IKNOT_OUT,ZKNOT_OUT,IORDER_OUT,ZTM_OUT,IBASIS_OUT,IOFF_OUT,Z_OUT,  &
   & IKNOT_W  ,ZKNOT_W  ,IORDER_W  ,ZTM_W  ,IBASIS_W  ,IOFF_W  ,Z_W  ,  &
   & KFLEV_IN,ZA)
ELSE
  ZA = 0.0_JPRB
  DO IJ=1, KFLEV_IN
    ZA(IJ,IJ) = 1.0_JPRB
  ENDDO
ENDIF

! stiffness matrix
IF( .NOT.LDVDA )THEN
  CALL SUVFE_MATRIX(LDINT_FROM_SURF,KTYPE, &
   & IKNOT_IN,ZKNOT_IN,IORDER_IN,ZTM_IN,IBASIS_IN,IOFF_IN,Z_IN,  &
   & IKNOT_W ,ZKNOT_W ,IORDER_W ,ZTM_W ,IBASIS_W ,IOFF_W ,Z_W ,  &
   & KFLEV_IN,ZB)
ELSE
  ZB = 0.0_JPRB
  DO IJ=1,KFLEV_IN
    ZB(IJ,IJ) = 1.0_JPRB
  ENDDO
ENDIF

IF( LDVDA )THEN

  IF(KTYPE /= 1)THEN
    CALL ABOR1("ERROR: SUVERTFEB - in the case of LDVDA, KTYPE can be 1 only")
  ENDIF
  ! GP -> VFE (der)
  CALL SETGP2VFE(LVFE_APPROX,KFLEV_IN,KFLEV_IN,PETA_IN,KTYPE_IN,IORDER_IN, &
   & IBASIS_IN,Z_IN,IOFF_IN,IKNOT_IN,ZKNOT_IN,ZGP2VFE)
  ! GP -> VFE (der)
  CALL SETGP2VFE(.FALSE.,KFLEV_IN,KFLEV_OUT,PETA_OUT,KTYPE_OUT,IORDER_OUT, &
   & IBASIS_OUT,Z_OUT,IOFF_OUT,IKNOT_OUT,ZKNOT_OUT,ZVFE2GP)

ELSE

  ! GP -> VFE (der)
  CALL SETGP2VFE(LVFE_APPROX,KFLEV_IN,KFLEV_IN,PETA_IN,KTYPE_IN,IORDER_IN, &
   & IBASIS_IN,Z_IN,IOFF_IN,IKNOT_IN,ZKNOT_IN,ZGP2VFE)
  ! VFE -> GP (der) (on output all values are derivatives or integrals)
  CALL SETGP2VFE(.FALSE.,KFLEV_IN,KFLEV_OUT,PETA_OUT,KTYPE_OUT,IORDER_OUT, &
   & IBASIS_OUT,Z_OUT,IOFF_OUT,IKNOT_OUT,ZKNOT_OUT,ZVFE2GP)

ENDIF

! check diagonal dominance of transformation matrix
WRITE(NULOUT,*) "ZGP2VFE:: diagonal dominance ", TRIM(CDTAG)
DO JLEV=1,KFLEV_IN
  DO IJ=1,KFLEV_IN
    IF(JLEV /= IJ)THEN
      IF(ABS(ZGP2VFE(JLEV,JLEV)) < ABS(ZGP2VFE(JLEV,IJ)))THEN
        WRITE(NULOUT,*) "PROBLEM WITH DIAGONAL DOMINANCE ", TRIM(CDTAG)
        ZDIFF = ABS(ZGP2VFE(JLEV,JLEV)) - ABS(ZGP2VFE(JLEV,IJ))
        WRITE(NULOUT,'(2I7,F15.9,E15.5)') JLEV, IJ, ABS(ZGP2VFE(JLEV,JLEV)), ZDIFF
      ENDIF
    ENDIF
  ENDDO
ENDDO

IF (LVFE_VERBOSE.AND.LOUTPUT.AND.NPRINTLEV >= 2) THEN
  WRITE(NULOUT,*) TRIM(CDTAG), " PETA_IN "
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(A,1X,I5,1X,300F12.7)') TRIM(CDTAG),JLEV,PETA_IN(JLEV)
  ENDDO

  WRITE(NULOUT,*) TRIM(CDTAG), " ZKNOT_IN "
  DO JLEV=1,IKNOT_IN
    WRITE(NULOUT,'(A,1X,I5,1X,300F12.7)') TRIM(CDTAG),JLEV,ZKNOT_IN(JLEV)
  ENDDO

  WRITE(NULOUT,*) TRIM(CDTAG), " ZGP2VFE:: GP -> VFE (der)"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(A,1X,I5,1X,300F12.7)') TRIM(CDTAG),JLEV,(ZGP2VFE(JLEV,IJ),IJ=1,KFLEV_IN)
  ENDDO

  WRITE(NULOUT,*) TRIM(CDTAG), " ZA :: MASS MATRIX to be inverted"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(A,1X,I5,1X,300F12.7)') TRIM(CDTAG),JLEV,(ZA(JLEV,IJ),IJ=1,KFLEV_IN)
  ENDDO

  WRITE(NULOUT,*) TRIM(CDTAG), " ZB:: STIFF matrix"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(A,1X,I5,1X,300F12.7)') TRIM(CDTAG),JLEV,(ZB(JLEV,IJ),IJ=1,KFLEV_IN)
  ENDDO

  WRITE(NULOUT,*) TRIM(CDTAG), " ZVFE2GP:: VFE -> GP (der)"
  DO JLEV=1,KFLEV_OUT
    WRITE(NULOUT,'(A,1X,I5,1X,300F12.7)') TRIM(CDTAG),JLEV,(ZVFE2GP(JLEV,IJ),IJ=1,KFLEV_IN)
  ENDDO
ENDIF

IF(.NOT.LDVDA)THEN
  CALL MINV_CALLER(.TRUE.,KFLEV_IN,ZA,ZAO)
  ZA(:,:)=ZAO(:,:)
ENDIF
CALL MINV_CALLER(.TRUE.,KFLEV_IN,ZGP2VFE,ZAO)
ZGP2VFE(:,:)=ZAO(:,:)

IF (LVFE_VERBOSE.AND.LOUTPUT.AND.NPRINTLEV >= 2) THEN
  WRITE(NULOUT,*) TRIM(CDTAG), " ZGP2VFE^(-1):: GP -> VFE (der)"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(A,1X,I5,1X,300F12.7)') TRIM(CDTAG),JLEV,(ZGP2VFE(JLEV,IJ),IJ=1,KFLEV_IN)
  ENDDO

  WRITE(NULOUT,*) TRIM(CDTAG), " ZA:: MASS matrix (inverted)"
  DO JLEV=1,KFLEV_IN
    WRITE(NULOUT,'(A,1X,I5,1X,300F12.7)') TRIM(CDTAG),JLEV,(ZA(JLEV,IJ),IJ=1,KFLEV_IN)
  ENDDO
ENDIF

! operator
IF( LDVDA )THEN
  POPER =  MATMUL(ZVFE2GP,ZGP2VFE)
ELSE
  POPER = MATMUL(ZVFE2GP,MATMUL(ZA,MATMUL(ZB,ZGP2VFE)))
ENDIF

IF (LVFE_VERBOSE.AND.LOUTPUT.AND.NPRINTLEV >= 2) THEN
  IF( KTYPE == -1 )THEN
    WRITE(NULOUT,*) TRIM(CDTAG), " POPER::VFE integral operator"
  ELSEIF( KTYPE == 1 )THEN
    WRITE(NULOUT,*) TRIM(CDTAG), " POPER::VFE first derivative operator"
  ELSEIF( KTYPE == 2 )THEN
    WRITE(NULOUT,*) TRIM(CDTAG), " POPER::VFE second derivative operator"
  ENDIF
  DO JLEV=1,KFLEV_OUT
    WRITE(NULOUT,'(A,1X,I5,1X,300F10.3)') TRIM(CDTAG),JLEV,(POPER(JLEV,IJ),IJ=1,KFLEV_IN)
  ENDDO
ENDIF

! ------------------------
! Test of operator quality
! ------------------------

IF (LVFE_VERBOSE) THEN
  CALL SUVFE_TESTOPER(CDTAG,'CST',LDINT_FROM_SURF,KTYPE,KFLEV_IN, &
   & PETA_IN,KTYPE_IN,KFLEV_OUT,PETA_OUT,POPER)
  CALL SUVFE_TESTOPER(CDTAG,'LIN',LDINT_FROM_SURF,KTYPE,KFLEV_IN, &
   & PETA_IN,KTYPE_IN,KFLEV_OUT,PETA_OUT,POPER)
  CALL SUVFE_TESTOPER(CDTAG,'QUA',LDINT_FROM_SURF,KTYPE,KFLEV_IN, &
   & PETA_IN,KTYPE_IN,KFLEV_OUT,PETA_OUT,POPER)
  CALL SUVFE_TESTOPER(CDTAG,'SIN',LDINT_FROM_SURF,KTYPE,KFLEV_IN, &
   & PETA_IN,KTYPE_IN,KFLEV_OUT,PETA_OUT,POPER)
ENDIF

!-------------------------
! Deallocate arrays
!-------------------------

IF (ALLOCATED(ZKNOT_IN))    DEALLOCATE(ZKNOT_IN)
IF (ALLOCATED(ZKNOT_OUT))   DEALLOCATE(ZKNOT_OUT)
IF (ALLOCATED(ZKNOT_W))     DEALLOCATE(ZKNOT_W)
IF (ALLOCATED(Z_IN))        DEALLOCATE(Z_IN)
IF (ALLOCATED(Z_OUT))       DEALLOCATE(Z_OUT)
IF (ALLOCATED(Z_W))         DEALLOCATE(Z_W)
IF (ALLOCATED(ZTM_IN))      DEALLOCATE(ZTM_IN)
IF (ALLOCATED(ZTM_OUT))     DEALLOCATE(ZTM_OUT)
IF (ALLOCATED(ZTM_W))       DEALLOCATE(ZTM_W)
IF (ALLOCATED(Z_IN_ETAMAX)) DEALLOCATE(Z_IN_ETAMAX)
IF (ALLOCATED(Z_OUT_ETAMAX))DEALLOCATE(Z_OUT_ETAMAX)
IF (ALLOCATED(Z_W_ETAMAX))  DEALLOCATE(Z_W_ETAMAX)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVERTFEB',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE SUVERTFEB

! ========================================================================================
! ========================================================================================

!     ------------------------------------------------------------------
!     Additional subroutines and functions: MULPOL, IPOL, EVPOL, DPOL,
!      GLOBAL2LOCAL, SETTM, SAMPLE_VALUE, SETGP2VFE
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
! IN:  pxmin, pxmax, korder, pol_x
! OUT: pol_t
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
EXTERNAL EVPOL
REAL(KIND=JPRB) :: SAMPLE_VALUE
EXTERNAL SAMPLE_VALUE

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
EXTERNAL SAMPLE_VALUE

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
SUBROUTINE SETGP2VFE(LDAPPROX,KIN,KOUT,PETA,KTYPE,KORDER, &
 & KBASIS,PSPLINE,KOFF,KKNOT,PKNOT,PMTF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMCVER   ,ONLY : RMINDETA

IMPLICIT NONE

! PMTF(M,N) - transformation matrix 
!     - transforms from KIN dimensional space into KOUT dimensional space 

LOGICAL,INTENT(IN)              :: LDAPPROX         ! if function is interpolated or approximated
INTEGER(KIND=JPIM),INTENT(IN)   :: KIN              ! dimension of input
INTEGER(KIND=JPIM),INTENT(IN)   :: KOUT             ! dimension of output
REAL(KIND=JPRB),INTENT(IN)      :: PETA (KOUT)      ! eta locations of output points
INTEGER(KIND=JPIM),INTENT(IN)   :: KTYPE(KOUT)      ! KTYPE=0 value, KTYPE=1 derivative 
INTEGER(KIND=JPIM),INTENT(IN)   :: KORDER           ! order of basis being evaluated in order
                                                    ! to define PMTF
INTEGER(KIND=JPIM),INTENT(IN)   :: KBASIS           ! number of basis functions of PSPLINE array
REAL(KIND=JPRB),INTENT(IN)      :: PSPLINE(KBASIS,KORDER,KORDER)
                                                    ! spline coefficients on local coordinates
INTEGER(KIND=JPIM),INTENT(IN)   :: KOFF             ! index of first non-zero function in PSPLINE
INTEGER(KIND=JPIM),INTENT(IN)   :: KKNOT            ! dimension of knot vector
REAL(KIND=JPRB),INTENT(IN)      :: PKNOT(KKNOT)     ! knot vector
REAL(KIND=JPRB),INTENT(OUT)     :: PMTF(KOUT,KIN)   ! transformation matrix

! local variables
INTEGER(KIND=JPIM)  :: JR,JC,JI
INTEGER(KIND=JPIM)  :: IK,IMIN,IMAX,ISEG,IFRST,ILAST
REAL(KIND=JPRB)     :: ZTT, ZSZ
REAL(KIND=JPRB)     :: ZPOL_DER(KORDER-1)
REAL(KIND=JPRB)     :: ZPOL_DDER(KORDER-2)
REAL(KIND=JPRB)     :: ZPOL_DDDER(KORDER-3)
REAL(KIND=JPRB)     :: ZHOOK_HANDLE

! external
REAL(KIND=JPRB) :: EVPOL
EXTERNAL EVPOL

IF (LHOOK) CALL DR_HOOK('SETGP2VFE',0,ZHOOK_HANDLE)

! index offset
IFRST =   1+KOFF
ILAST = KIN+KOFF

! initialize matrix
PMTF   = 0.0_JPRB

DO JR=1,KOUT

  ! find in which interval of knots is eta_full(i)
  ! interval is: t(k) < eta_full(ii) < t(k+1)
  IK = -1
  DO JI=1,KKNOT-1
    ZSZ = ABS(PKNOT(JI+1)-PKNOT(JI)) 
    IF( ZSZ > RMINDETA )THEN
      IF( (PETA(JR) >= PKNOT(JI)) .AND. (PETA(JR) <= PKNOT(JI+1)) )THEN
        IK = JI
      ENDIF
    ENDIF
  ENDDO
  IF( IK == -1 )THEN
    WRITE(NULOUT,*) "(E) ERROR IN SETGP2VFE. ETA NOT FOUND WITHIN KNOTS"
    CALL  EXIT(-1)
  ENDIF

  ! minimum and maximum basis functions above interval
  ! take care to index only basis functions i=IFRST,ILAST
  IMIN = MAX(IFRST     ,IK + 1 - KORDER)
  IMAX = MIN(ILAST     ,IK + 1 - 1     )

  ! local coordinate above interval
  ZSZ = PKNOT(IK+1) - PKNOT(IK)
  ZTT = ( PETA(JR) - PKNOT(IK) )/ZSZ

  IF( KTYPE(JR) == 0 )THEN

    ! if VALUE is prescibed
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

    ! if DERIVATIVE is prescibed
    DO JC=IMIN,IMAX
      ISEG = IK + 1 - JC 
      ZPOL_DER = 0.0_JPRB
      CALL DPOL(KORDER,PSPLINE(JC,ISEG,:),KORDER-1,ZPOL_DER)      
      PMTF(JR,JC-KOFF) = EVPOL(KORDER-1,ZPOL_DER,ZTT)/ZSZ
    ENDDO

  ELSEIF( KTYPE(JR) == 2 )THEN

    ! if SECOND DERIVATIVE is prescibed
    DO JC=IMIN,IMAX
      ISEG = IK + 1 - JC
      ZPOL_DER = 0.0_JPRB
      CALL DPOL(KORDER,PSPLINE(JC,ISEG,:),KORDER-1,ZPOL_DER)
      CALL DPOL(KORDER-1,ZPOL_DER,KORDER-2,ZPOL_DDER)
      PMTF(JR,JC-KOFF) = EVPOL(KORDER-2,ZPOL_DDER,ZTT)/(ZSZ**2)
    ENDDO

  ELSEIF( KTYPE(JR) == 3 )THEN

    ! if THIRD DERIVATIVE is prescibed
    DO JC=IMIN,IMAX
      ISEG = IK + 1 - JC
      ZPOL_DER = 0.0_JPRB
      CALL DPOL(KORDER,PSPLINE(JC,ISEG,:),KORDER-1,ZPOL_DER)
      CALL DPOL(KORDER-1,ZPOL_DER,KORDER-2,ZPOL_DDER)
      CALL DPOL(KORDER-2,ZPOL_DDER,KORDER-3,ZPOL_DDDER)
      PMTF(JR,JC-KOFF) = EVPOL(KORDER-3,ZPOL_DDDER,ZTT)/(ZSZ**3)
    ENDDO

  ELSE

    CALL ABOR1("ERROR: UNDEFINED KTYPE IN SETGP2VFE")

  ENDIF

ENDDO ! JR

IF (LHOOK) CALL DR_HOOK('SETGP2VFE',1,ZHOOK_HANDLE)
END SUBROUTINE SETGP2VFE
