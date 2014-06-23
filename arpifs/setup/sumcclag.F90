SUBROUTINE SUMCCLAG(KULOUT)

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOEPHY   , ONLY : LECURR, LE4ALB   
USE YOMMCC   , ONLY : NCLIMTOT ,NCLIMR   ,NCLIGC   ,NCLIAER, &
 & NDIFC    ,NJDCR    ,NP1      ,NP2      ,CLIMR    ,&
 & NOACOMM  ,LMCC03   ,LMCC04   ,&
 & LMCCEC   ,LMCCIEC  ,&
 & LMCC05   ,NFRCPL   ,&
 & LNEMOCOUP, LNEMO1WAY, NJDCR1, LNEMOLIMGET, LNEMOLIMPUT, &
 & TEMPSEA, FRACICE, TEMPICE, ALBICE, THKICE, SNTICE, &
 & LMCCDYNSEAICE, &
 & TAUX_OCE, TAUY_OCE, TAUX_ICE, TAUY_ICE, &
 & QS___OCE, QS___ICE, QNS__OCE, QNS__ICE, DQDT_ICE, &
 & EVAP_TOT, EVAP_ICE, PRCP_LIQ, PRCP_SOL, &
 & ZLAKE, OCEANBC, &
 & RUNOFF, OCERUNOFF
USE YOMCT0   , ONLY : NSTOP, NPRINTLEV, LALLOPR
USE YOMDYN   , ONLY : YRDYN
USE YOMGEM   , ONLY : YRGEM
USE YOMMP0   , ONLY : MYPROC
USE YOMCOM   , ONLY : SSTMSK, OMLDTH, GTTLIN, SSTPRE
USE YOM_YGFL , ONLY : YGFL
USE YOMLUN   , ONLY : NULOUT
USE YOS_SOIL , ONLY : RCIMIN

!**** *SUMCCLAG* * - ROUTINE TO INITIALIZE SWITCHES FOR THE CLIMATE VERSION

!     PURPOSE.
!     --------
!        SET DEFAULT VALUES, THEN READS NAMELIST NAMMCC

!**   INTERFACE.
!     ----------
!        *CALL* *SUMCCLAG(...)*

!     EXPLICIT ARGUMENTS :  KULOUT
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMMCC

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!      Michel Deque *CNRM*
!      ORIGINAL : 92-09-15

!     MODIFICATIONS.
!     --------------
!      Modified by M.Hamrud     : 04-10-01 CY28 Cleaning
!      Modified by D. Giard     : 04-09-15 new 923 configurations allowed
!      Modified by A.Alias      : GMEGEC/EAC list of modifications
!      JPh. Piedelievre : coupled model in distributed memory mode.
!                                 coupled model in UPDCPL mode (LMCC05,NFRCPL)
!      JJMorcrette, 20060605 MODIS albedo
!      JJMorcrette, 20061026 DU, BC, OM, SU, VOL, SOA climatological fields
!      S. Boussetta/G.Balsamo      May 2009   (Add switch for variable LAI: LLELAIV)
!      A.Alias    ,20091014 new keys LCURR and LGELAT added
!                           MPI1 + ocean currents (J-F. Gueremy)
!                           Print of NOACOMM added (E.Maisonnave)
!      K. Yessad (Jan 2012): remove old 923
!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM)               :: IOPROC, ISTEP, ITIM
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL    :: LLP, LLELAIV

!      ----------------------------------------------------------------

#include "inicou.intfb.h"
#include "sucom.intfb.h"

!      ----------------------------------------------------------------
ASSOCIATE(NGPTOT=>YRGEM%NGPTOT, &
 & NACTAERO=>YGFL%NACTAERO, &
 & TSTEP=>YRDYN%TSTEP)
IF (LHOOK) CALL DR_HOOK('SUMCCLAG',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IF(LMCC05.AND.NFRCPL <= NSTOP) THEN
  ALLOCATE(OMLDTH(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'OMLDTH    ',SIZE(OMLDTH),SHAPE(OMLDTH)
  ALLOCATE(GTTLIN(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'GTTLIN    ',SIZE(GTTLIN),SHAPE(GTTLIN)
  ALLOCATE(SSTPRE(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'SSTPRE    ',SIZE(SSTPRE),SHAPE(SSTPRE)
  ALLOCATE(SSTMSK(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'SSTMSK    ',SIZE(SSTMSK),SHAPE(SSTMSK)
ENDIF
! To initialize the YOMCOM common used by the COM coupling.

NCLIGC(:)=-999
LLELAIV = .TRUE.

IF (LMCCEC) THEN  !BOUNDARY CONDITIONS UPDATED BY ECMWF ROUTINES
  IF (LMCC04.AND.(.NOT.LNEMO1WAY)) THEN !OASIS COUPLER ACTIVE IN ECMWF ROUTINES
    IF((.not.LE4ALB) .and. (.not.LLELAIV) .and. (.not.LECURR) ) THEN !NO( MODIS albedo + variable LAI + ocean current)
        NCLIMTOT=3
        NCLIMR=1
        NCLIGC(1)=174
        NCLIGC(2)=139
        NCLIGC(3)=31
     ENDIF
    IF((.not.LE4ALB) .and. (.not.LLELAIV) .and. (LECURR) ) THEN !NO( MODIS albedo + variable LAI) + ocean current
        NCLIMTOT=5
        NCLIMR=1
        NCLIGC(1)=174
        NCLIGC(2)=139
        NCLIGC(3)=31
        NCLIGC(4)=131
        NCLIGC(5)=132
     ENDIF
    IF((LE4ALB) .and. (.not.LLELAIV) .and. (.not.LECURR) ) THEN ! MODIS albedo + No(variable LAI + ocean current)
        NCLIMTOT=7
        NCLIMR=5
        NCLIGC(1)=174
        NCLIGC(2)=15
        NCLIGC(3)=16
        NCLIGC(4)=17
        NCLIGC(5)=18
        NCLIGC(6)=139
        NCLIGC(7)=31
    ENDIF
    IF((.not.LE4ALB) .and. (LLELAIV) .and. (.not.LECURR) ) THEN ! variable LAI  + No(MODIS albedo + ocean current)
        NCLIMTOT=5
        NCLIMR=3
        NCLIGC(1)=174
        NCLIGC(2)=139
        NCLIGC(3)=31
        NCLIGC(4)=66
        NCLIGC(5)=67
    ENDIF
    IF((LE4ALB) .and. (.not.LLELAIV) .and. (LECURR) ) THEN !No variable LAI  + (MODIS albedo + ocean current)
        NCLIMTOT=9
        NCLIMR=5
        NCLIGC(1)=174
        NCLIGC(2)=15
        NCLIGC(3)=16
        NCLIGC(4)=17
        NCLIGC(5)=18
        NCLIGC(6)=139
        NCLIGC(7)=31
        NCLIGC(8)=131
        NCLIGC(9)=132
    ENDIF
    IF((LE4ALB) .and. (LLELAIV) .and. (.not.LECURR) ) THEN !( variable LAI  + MODIS albedo) + No ocean current
        NCLIMTOT=9
        NCLIMR=7
        NCLIGC(1)=174
        NCLIGC(2)=15
        NCLIGC(3)=16
        NCLIGC(4)=17
        NCLIGC(5)=18
        NCLIGC(6)=66
        NCLIGC(7)=67
        NCLIGC(8)=139
        NCLIGC(9)=31
    ENDIF
    IF((.not.LE4ALB) .and. (LLELAIV) .and. (LECURR) ) THEN !(variable LAI  + ocean current) + No MODIS albedo 
        NCLIMTOT=7
        NCLIMR=3
        NCLIGC(1)=174
        NCLIGC(2)=66
        NCLIGC(3)=67
        NCLIGC(4)=139
        NCLIGC(5)=31
        NCLIGC(6)=131
        NCLIGC(7)=132
    ENDIF
    IF((LE4ALB) .and. (LLELAIV) .and. (LECURR) ) THEN ! variable LAI  + MODIS albedo +  ocean current
        NCLIMTOT=11
        NCLIMR=7
        NCLIGC(1)=174
        NCLIGC(2)=15
        NCLIGC(3)=16
        NCLIGC(4)=17
        NCLIGC(5)=18
        NCLIGC(6)=66
        NCLIGC(7)=67
        NCLIGC(8)=139
        NCLIGC(9)=31
        NCLIGC(10)=131
        NCLIGC(11)=132
    ENDIF
    IF (NACTAERO > 0 ) THEN
      NCLIAER(1) =210052
      NCLIAER(2) =210053
      NCLIAER(3) =210054
      NCLIAER(4) =210031
      NCLIAER(5) =210032
      NCLIAER(6) =210033
      NCLIAER(7) =210034
      NCLIAER(8) =210035
      NCLIAER(9) =210036
      NCLIAER(10)=210037
      NCLIAER(11)=210038
      NCLIAER(12)=210039
      NCLIAER(13)=210040
      NCLIAER(14)=210041
      NCLIAER(15)=210042
      NCLIAER(16)=210043
    ENDIF

  ELSE  !OASIS COUPLER NOT ACTIVE IN ECMWF ROUTINES
    IF((.not.LE4ALB) .and. (.not.LLELAIV)) THEN !NO( MODIS albedo + variable LAI)
        NCLIMR=3
        NCLIMTOT=NCLIMR
        NCLIGC(1)=31
        NCLIGC(2)=139
        NCLIGC(3)=174
     ENDIF
    IF((LE4ALB) .and. (.not.LLELAIV)) THEN ! MODIS albedo + No(variable LAI)
        NCLIMR=7
        NCLIMTOT=NCLIMR
        NCLIGC(1)=31
        NCLIGC(2)=139
        NCLIGC(3)=174
        NCLIGC(4)=15
        NCLIGC(5)=16
        NCLIGC(6)=17
        NCLIGC(7)=18
    ENDIF
    IF((.not.LE4ALB) .and. (LLELAIV)) THEN ! variable LAI  + No(MODIS albedo)
        NCLIMR=5
        NCLIMTOT=NCLIMR
        NCLIGC(1)=31
        NCLIGC(2)=139
        NCLIGC(3)=174
        NCLIGC(4)=66
        NCLIGC(5)=67
    ENDIF
    IF((LE4ALB) .and. (LLELAIV)) THEN ! variable LAI  + MODIS albedo
        NCLIMR=9
        NCLIMTOT=NCLIMR
        NCLIGC(1)=31
        NCLIGC(2)=139
        NCLIGC(3)=174
        NCLIGC(4)=15
        NCLIGC(5)=16
        NCLIGC(6)=17
        NCLIGC(7)=18
        NCLIGC(8)=66
        NCLIGC(9)=67
    ENDIF

  ENDIF  !END OASIS COUPLER ACTIVE IN ECMWF ROUTINES

  IF (LMCCIEC) THEN !THE BOUNDARY CONDITIONS (SST) ARE INTERPOLATED IN TIME
    NP1=1
    NP2=2
    ITIM=2
  ELSE !THE BOUNDARY CONDITIONS (SST) ARE NOT INTERPOLATED IN TIME
    NP1=1
    NP2=NP1
    ITIM=1
  ENDIF !END THE BOUNDARY CONDITIONS (SST) ARE INTERPOLATED IN TIME

  IF(NCLIMR == 0) THEN
    NDIFC=-999
    NJDCR=-999
  ENDIF

  NJDCR1=-999

! Allocates the necessary space

  ALLOCATE(CLIMR(NGPTOT,ITIM,NCLIMTOT))
  IF(NPRINTLEV >= 1.OR. LALLOPR)&
   & WRITE(KULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)")&
   & 'CLIMR     ',SIZE(CLIMR   ),SHAPE(CLIMR    )  

  ALLOCATE(ZLAKE(NGPTOT,ITIM,2))

  ALLOCATE(OCEANBC(NGPTOT,2))
  WRITE(NULOUT,*) 'OCEANBC ALLOCATED'

ENDIF  !END BOUNDARY CONDITIONS UPDATED BY ECMWF ROUTINES

CALL SUCOM (KULOUT)

! ALLOCATE LIM GET/PUT ARRAYS

! Kristian. Temporary For NEMO/LIM change rcimin
IF (LMCCDYNSEAICE) THEN
   RCIMIN=0.005_JPRB
   WRITE(UNIT=KULOUT,FMT='(A)')'SUMCC: DYNAMIC SEA ICE SWITCH.'
   WRITE(UNIT=KULOUT,FMT='(A,F10.6)')'RCIMIN RESET TO ',RCIMIN
ENDIF

IF(LNEMOLIMGET) THEN
   ALLOCATE(TEMPSEA(NGPTOT)); TEMPSEA(:)=0.0_JPRB
   ALLOCATE(FRACICE(NGPTOT)); FRACICE(:)=0.0_JPRB
   ALLOCATE(TEMPICE(NGPTOT)); TEMPICE(:)=0.0_JPRB
   ALLOCATE(ALBICE(NGPTOT)); ALBICE(:)=0.0_JPRB
   ALLOCATE(THKICE(NGPTOT)); THKICE(:)=0.0_JPRB
   ALLOCATE(SNTICE(NGPTOT)); SNTICE(:)=0.0_JPRB
ENDIF
IF(LNEMOLIMPUT) THEN
   ALLOCATE(TAUX_OCE(NGPTOT)); TAUX_OCE(:)=0.0_JPRB
   ALLOCATE(TAUY_OCE(NGPTOT)); TAUY_OCE(:)=0.0_JPRB
   ALLOCATE(TAUX_ICE(NGPTOT)); TAUX_ICE(:)=0.0_JPRB
   ALLOCATE(TAUY_ICE(NGPTOT)); TAUY_ICE(:)=0.0_JPRB
   ALLOCATE(QS___OCE(NGPTOT)); QS___OCE(:)=0.0_JPRB
   ALLOCATE(QS___ICE(NGPTOT)); QS___ICE(:)=0.0_JPRB
   ALLOCATE(QNS__OCE(NGPTOT)); QNS__OCE(:)=0.0_JPRB
   ALLOCATE(QNS__ICE(NGPTOT)); QNS__ICE(:)=0.0_JPRB
   ALLOCATE(DQDT_ICE(NGPTOT)); DQDT_ICE(:)=0.0_JPRB
   ALLOCATE(EVAP_TOT(NGPTOT)); EVAP_TOT(:)=0.0_JPRB
   ALLOCATE(EVAP_ICE(NGPTOT)); EVAP_ICE(:)=0.0_JPRB
   ALLOCATE(PRCP_LIQ(NGPTOT)); PRCP_LIQ(:)=0.0_JPRB
   ALLOCATE(PRCP_SOL(NGPTOT)); PRCP_SOL(:)=0.0_JPRB

   ALLOCATE(RUNOFF(NGPTOT),OCERUNOFF(NGPTOT))
   RUNOFF(:) = 0.0_JPRB
   OCERUNOFF(:) = 0.0_JPRB
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!      ----------------------------------------------------------------

!*       4.    PREPARES SIGNAL FOR OCEAN COUPLER.
!              ----------------------------------

! With OASIS, IOPROC must be 1. (see wrcodm.F)
IOPROC=1

IF((.NOT.LNEMOCOUP).AND.((LMCC03.AND.NOACOMM /= 5).OR.(LMCC04)))THEN
  ISTEP=INT(TSTEP)
  IF (NOACOMM == 5) THEN
     WRITE(KULOUT,'(A)')'OASIS3 run in SUMCCLAG'
  ELSE
  IF (LMCC03) THEN
    IF (MYPROC == IOPROC) CALL INICOU(NSTOP,NFRCPL,ISTEP)
  ELSE
    CALL INICOU(NSTOP,NFRCPL,ISTEP)
  ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUMCCLAG',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUMCCLAG
