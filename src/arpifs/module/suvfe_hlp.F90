MODULE SUVFE_HLP
IMPLICIT NONE

CONTAINS

! ======================================================================================================
! ======================================================================================================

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
REAL   (KIND=JPRB) :: ZTM(KORDER,KORDER)
REAL   (KIND=JPRB) :: ZT, ZEPS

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

CALL MINV_CALLER(.TRUE.,KORDER,PTM,ZTM)
PTM(:,:)=ZTM(:,:)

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
REAL(KIND=JPRB),INTENT(IN)      :: PSPLINE(KBASIS,KORDER,KORDER)    ! spline coefficients on local coordinates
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
REAL(KIND=JPRB)     :: ZHOOK_HANDLE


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

  ELSE

    CALL ABOR1("ERROR: UNDEFINED KTYPE IN SETGP2VFE")

  ENDIF

ENDDO ! JR

IF (LHOOK) CALL DR_HOOK('SETGP2VFE',1,ZHOOK_HANDLE)
END SUBROUTINE SETGP2VFE

END MODULE SUVFE_HLP

