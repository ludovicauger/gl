SUBROUTINE SUVFE_KNOT(KNTYPE,KN,KC,KFLEV_IN,PETA_IN,PX)

!**** *SUVFE_KNOT*  - define VFE vertical operator (B-splines): compute knots

!**   Interface.
!     ----------

!     *CALL* SUVFE_KNOT

!     Explicit arguments :
!     --------------------
!      * INPUT:
!        KNTYPE     : type.
!                     KNTYPE = 1   -  knots are regular in eta (full levels ingnored)
!                     KNTYPE = 2   -  knots concide with model full levels except close to boundaries 
!                     KNTYPE = 3   -  knots computed as a average in between full model levels (this is very stable method
!                                     but model full levels are not identical with knots
!        KN         : number of basis functions to compute
!        KC         : order of spline (C=2 is linear basis)
!        KFLEV_IN   : dimension for PETA_IN
!        PETA_IN    : full level eta coordinates (option)

!      * OUTPUT:
!        PX         : knots computed as expected by routine basis (regular knots for the time being)

!     Method.
!     -------
!        - traditional addition of multiple knots at the corners 
!        - uniform resolution
!        - domain size <0,1>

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

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : LOUTPUT, NPRINTLEV
USE YOMLUN   , ONLY : NULOUT

!-------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KN
INTEGER(KIND=JPIM),INTENT(IN) :: KC
INTEGER(KIND=JPIM),INTENT(IN) :: KNTYPE
INTEGER(KIND=JPIM),INTENT(IN) :: KFLEV_IN
REAL(KIND=JPRB),INTENT(IN)    :: PETA_IN(KFLEV_IN)
REAL(KIND=JPRB),INTENT(OUT)   :: PX(KN+KC)

!-------------------------------------------------

INTEGER(KIND=JPIM) :: IKNOTS, JI, JJ, IK, INTERNALS, IAVE
REAL(KIND=JPRB), ALLOCATABLE :: ZK(:)
INTEGER(KIND=JPIM) :: IFRST
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!-------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVFE_KNOT',0,ZHOOK_HANDLE)
!-------------------------------------------------

ALLOCATE( ZK(KFLEV_IN) )

! number of knots
IKNOTS = KN + KC

! number of internal nodes
INTERNALS = KN - KC

IF( INTERNALS < 0 )THEN
  WRITE(NULOUT,*) "Error in SUVFE_KNOT. Order of splines is too high"
  WRITE(NULOUT,*) "Error in SUVFE_KNOT. Maximum allowed is:", KN
  CALL ABOR1("ERROR IN SUVFE_KNOT")
ENDIF
   
! multiple first node 
! order of multiplicity = KC
DO JI=1,KC
  PX(JI) = 0.0_JPRB
ENDDO

! multiple last node
DO JI=1,KC
  PX(KC + INTERNALS + JI) = 1.0_JPRB
ENDDO

IF( KNTYPE == 3 )THEN

  IAVE = KFLEV_IN - INTERNALS + 1
  
  IF( IAVE <= 0 )THEN
    WRITE(NULOUT,*) "(ERR) NOT POSSIBLE TO COMPUTE KNOTS FROM ETA_FULL"
    WRITE(NULOUT,*) "(ERR) DIFFERENT METHOD MUST BE IMPLEMENTED       "
    CALL EXIT(-1)
  ELSE
    ZK(1:KFLEV_IN) = PETA_IN
  ENDIF

ENDIF

! first full level to be used as a knot
IFRST = INT( (KFLEV_IN - INTERNALS)/2 )

DO JI=1,INTERNALS

  IK = JI+KC

  IF( KNTYPE == 1 )THEN

    ! regular distribution of knots
    PX(IK) = REAL(JI,JPRB)/REAL(INTERNALS+1,JPRB)

  ELSEIF( KNTYPE == 2 )THEN

    PX(IK) = PETA_IN(IFRST+JI)

  ELSEIF( KNTYPE == 3 )THEN

    ! nonregular internal nodes based on full levels distribution
    PX(IK) = 0.0_JPRB
    DO JJ = 1,IAVE
      PX(IK) = PX(IK) + ZK(JI+JJ-1)
    ENDDO
    PX(IK) = PX(IK)/REAL(IAVE,JPRB)
    WRITE(NULOUT,*) "(DBG) KNOT"

  ELSE
  
    CALL ABOR1("(E) unknown definition of knot distribution in VFE (SUBROUTINE SUVFE_KNOT)")

  ENDIF

ENDDO

! debugging I/O
IF( KNTYPE == 1 )THEN
  WRITE(NULOUT,*) "SUVFE_KNOT: REGULAR KNOT SEQUENCE"
ELSEIF( KNTYPE == 2 )THEN
  WRITE(NULOUT,*) "SUVFE_KNOT: FULL LEVELS EXCEPT CLOSE TO BOUNDARIES"
ELSEIF( KNTYPE == 3 )THEN
  WRITE(NULOUT,*) "SUVFE_KNOT: AVERAGING OF ",IAVE," LEVELS"
ENDIF

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,*) "SUVFE_KNOT: SEQUENCE"
  DO JI=1,IKNOTS-1
    WRITE(NULOUT,'(I3.3,1X,2F10.5)') JI,PX(JI),PX(JI+1)-PX(JI)
  ENDDO
  WRITE(NULOUT,'(I3.3,1X,2F10.5)') IKNOTS,PX(IKNOTS)
ENDIF

!-------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVFE_KNOT',1,ZHOOK_HANDLE)
END SUBROUTINE SUVFE_KNOT
