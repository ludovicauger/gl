SUBROUTINE PREPFDB

!**** *PREPFDB* - prepare FDB for output

!     Purpose.
!     --------
!     Set FDB parameters

!**   Interface.
!     ----------
!        *CALL* *PREPFDB

!        Explicit arguments :     NONE
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------

!     Externals.  ISETVALFDB ,UPDCAL
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 00-02-02 From WR..
!       Modified : 01-05-03  D. Richardson - multi-analysis stream
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R.Buizza : 10-03-2005 VAREPS
!        M.Leutbecher  30-Mar-2011 Correct computation of VAREPS date/time
!        K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : CTYPE, LOBSC1, NSTEPINI
USE YOMCT3   , ONLY : NSTEP
USE YOMGRIB  , ONLY : NREFERENCE, NLEG
USE YOMOPH   , ONLY : YROPH
USE YOMRIP0  , ONLY : NINDAT, NSSSSS
USE YOMRIP   , ONLY : YRRIP
USE YOMLUN   , ONLY : NULOUT
USE YOMVAREPS, ONLY : NFCHO_TRUNC_INI, NFCLENGTH_INI, LVAREPS
USE YOMDYNCORE,ONLY : LPPSTEPS

USE FDBSUBS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS

CHARACTER :: CLDATE*8,CLTIME*2,CLSTEP*6

INTEGER(KIND=JPIM)  ::  ISEC
INTEGER(KIND=JPIM)  ::  ISTAT,IDD,IMM,IYYYY,IHOUR1,ID1,IM1,IYYYY1,IHOUR,IYYMMD,IHOURS
INTEGER(KIND=JPIM)  ::  IFCHO_RES,IFCDA_INI,ISHOUR,IHDAY
INTEGER(KIND=JPIM) :: ILMO(12)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "updcal.intfb.h"
#include "fcttim.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREPFDB',0,ZHOOK_HANDLE)
ASSOCIATE(NFDBREF=>YROPH%NFDBREF, &
 & TSTEP=>YRRIP%TSTEP)
!     ------------------------------------------------------------------

ISHOUR=3600
IHDAY=24

ISEC  = NSTEP*TSTEP
IHOUR = ISEC/ISHOUR

! Stream dependent settings !!Never changes move to initial

!!$SELECT CASE (NSTREAM)
!!$CASE(1036) ! Sensitivity forecast
!!$  WRITE(CLSENSJ,'(I1.1)') NJDIAG
!!$  WRITE(CLSENSI,'(I2.2)') NJITER
!!$  ISTAT = ISETVALFDBSUBS(NFDBREF,'diagnostic',CLSENSJ)
!!$  ISTAT = ISETVALFDBSUBS(NFDBREF,'iteration',CLSENSI)
!!$END SELECT


IF(LVAREPS.AND.(NLEG >= 2)) THEN

! VAREPS: define initial date/time for FDB

  IDD    = NDD(NINDAT)
  IMM    = NMM(NINDAT)
  IYYYY  = NCCAA(NINDAT)
  IHOURS = NSSSSS/ISHOUR

  IFCDA_INI=NFCHO_TRUNC_INI/IHDAY
  IFCHO_RES=NFCHO_TRUNC_INI-IFCDA_INI*IHDAY
  IHOUR1=IHOURS-IFCHO_RES
  IF (IHOUR1<0) THEN
    IHOUR1=IHOUR1+24
    IFCDA_INI=IFCDA_INI+1
  ENDIF
  CALL UPDCAL(IDD,IMM,IYYYY,-IFCDA_INI,ID1,IM1,IYYYY1,ILMO,NULOUT)

!   VAREPS: 
!   - change forecast step: add NFCHO_TRUNC_INI to IHOUR 
!   - check if overlap period, then write in stream STREAMOVERLAP

  IHOUR=IHOUR+NFCHO_TRUNC_INI

  IF(IHOUR <= NFCLENGTH_INI) THEN
    IF(NREFERENCE > 0 ) THEN   
        ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','efho')
    ELSE
        ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','efov')
    ENDIF
  ELSE
    IF(NREFERENCE > 0 ) THEN   
        ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','enfh')
    ELSE
        ISTAT = ISETVALFDBSUBS(NFDBREF,'stream','enfo')
    ENDIF
 ENDIF 

!   VAREPS: define data and time

  IYYMMD = ID1+100*IM1+10000*IYYYY1
  WRITE(CLDATE,'(I8.8)') IYYMMD
  IF(NREFERENCE > 0 ) THEN   
     ISTAT = ISETVALFDBSUBS(NFDBREF,'hdate',CLDATE)
  ELSE
     ISTAT = ISETVALFDBSUBS(NFDBREF,'date',CLDATE)
  ENDIF
  WRITE(CLTIME,'(I2.2)') IHOUR1
  ISTAT = ISETVALFDBSUBS(NFDBREF,'time',CLTIME)
ELSE
  IF(CTYPE == 'fc'.AND.LOBSC1) THEN
    IHOUR=IHOUR+NSTEPINI
  ENDIF
ENDIF

IF( LPPSTEPS ) THEN
  WRITE(CLSTEP,'(I6.6)') NSTEP
ELSE
  WRITE(CLSTEP,'(I6.6)') IHOUR
ENDIF

ISTAT = ISETVALFDBSUBS(NFDBREF,'step',CLSTEP)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PREPFDB',1,ZHOOK_HANDLE)
END SUBROUTINE PREPFDB
