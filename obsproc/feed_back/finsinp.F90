SUBROUTINE FINSINP(PCMAREP,KCMAREP,LDPSPRE,KPPOS,KPOS,KPOSLN,KDPR)

!**** SUBROUTINE FINSINP - FIND VARIABLES POSITIONS IN SINGLE LEVEL
!                          CMA REPORT

!        D. VASILEVIC    ECMWF     02/02/93

!     PURPOSE
!     -------

!        FIND OUT RELEVANT POSITIONS FOR CMA VARIABLES

!**   INTERFACE
!     ---------

!        CALL FINSINP(PCMAREP,KCMAREP,LDPSPRE,KPPOS,
!                     KPOS,KPOSLN,KDPR)
!     WHERE:
!            PCMAREP= CMA REPORT
!            KCMAREP= CMA REPORT
!            LDPSPRE= Ps PRESENT AS ANALYSIS VARIABLE
!            KPPOS  = PRESSURE POSITION (WHEN P VERTICAL COORDINATE)
!            KPOS   = ARRAY TO STORE POSITIONS
!            KPOSLN = KPOS LEN.
!            KDPR   = NO. OF PRESENT VARIABLES

!        FINSINP IS CALLED BY SUBROUTINES SYNOPOUT, ETC.

!     METHOD
!     ------


!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXCRL
USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN
USE YOMCMBDY , ONLY : NCMVNM   ,NCMVAR
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNUMC  , ONLY : RMDI


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KDPR
INTEGER(KIND=JPIM) :: KPOSLN
INTEGER(KIND=JPIM) :: KPPOS

!     DUMMY LOGICAL SCALARS
LOGICAL LDPSPRE

REAL(KIND=JPRB) ::PCMAREP(NMXCRL)


!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KPOS   (KPOSLN),KCMAREP(NMXCRL)


!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IEND, IPPPPOS, IPRHPOS, IPTTPOS, IPUUPOS,&
             &IPVVPOS, IPZZPOS, ISKIP, ISTART, J

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: ZRHDMAX, ZRHDMIN, ZRHVMAX


!*
!-----------------------------------------------------------------------

!        1.             FIND OUT ANALYSIS VARIBALE POSITIONS
!                       ------------------------------------


!*          1.1         PRESET

DO J=1,KPOSLN
  KPOS(J)=0
ENDDO

KPPOS   =    0
KDPR    =    0

IPPPPOS =    0
IPZZPOS =    0
IPUUPOS =    0
IPVVPOS =    0
IPTTPOS =    0
IPRHPOS =    0

ZRHVMAX =  127._JPRB
ZRHDMAX =  127._JPRB
ZRHDMIN = -127._JPRB

!*          1.2         LOOP OVER CMA REPORT FOR ANALYSIS VARIABLES

ISTART = KCMAREP(NCMHLN)
IEND   = KCMAREP(NCMRLN) - 1
ISKIP  = MAX(1,KCMAREP(NCMBLN))
DO J=ISTART,IEND,ISKIP

!*          1.2.1       Ps

  IF(KCMAREP(J+NCMVNM) == NVNUMB( 47))          THEN
    KDPR    = KDPR+1
    IPPPPOS = J

!*          1.2.2       U COMPONENT

  ELSEIF(KCMAREP(J+NCMVNM) == NVNUMB(  1).OR.&
   &KCMAREP(J+NCMVNM) == NVNUMB( 56)    ) THEN
    KPOS(1) = J
    KDPR    = KDPR+1
    IPUUPOS = J

!*          1.2.3       V COMPONENT

  ELSEIF(KCMAREP(J+NCMVNM) == NVNUMB(  2).OR.&
   &KCMAREP(J+NCMVNM) == NVNUMB( 57)    ) THEN
    KPOS(2) = J
    KDPR    = KDPR+1
    IPVVPOS = J

!*          1.2.4       Z

  ELSEIF(KCMAREP(J+NCMVNM) == NVNUMB(  3)    ) THEN
    KPOS(3) = J
    KDPR    = KDPR+1
    IPZZPOS = J

!*          1.2.5       T

  ELSEIF(KCMAREP(J+NCMVNM) == NVNUMB(  8).OR.&
   &KCMAREP(J+NCMVNM) == NVNUMB( 10)    ) THEN
    KPOS(4) = J
    KDPR    = KDPR+1
    IPTTPOS = J

!*          1.2.6       RH

  ELSEIF(KCMAREP(J+NCMVNM) == NVNUMB(  5).OR.&
   &KCMAREP(J+NCMVNM) == NVNUMB(  7)    ) THEN
    KPOS(5) = J
    KDPR    = KDPR+1
    IPRHPOS = J
    IF(PCMAREP(J+NCMVAR) /= RMDI)     THEN
      PCMAREP(J+NCMVAR) = MIN(PCMAREP(J+NCMVAR)*100._JPRB,ZRHVMAX)
    ENDIF
  ENDIF
ENDDO

!*          1.3         IN CASE Ps NOT VARIABLE, DECIDE WHICH
!                       PRESSURE TO TAKE

IF(IPPPPOS == 0)           THEN
  IF(IPZZPOS /= 0)           THEN
    KPPOS = IPZZPOS
  ELSEIF(IPUUPOS /= 0)      THEN
    KPPOS = IPUUPOS
  ELSEIF(IPVVPOS /= 0)      THEN
    KPPOS = IPVVPOS
  ELSEIF(IPTTPOS /= 0)      THEN
    KPPOS = IPTTPOS
  ELSEIF(IPRHPOS /= 0)      THEN
    KPPOS = IPRHPOS
  ENDIF
  LDPSPRE = .FALSE.
ELSE
  KPPOS = IPPPPOS
  LDPSPRE = .TRUE.
ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FINSINP


