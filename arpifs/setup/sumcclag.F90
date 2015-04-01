SUBROUTINE SUMCCLAG(KULOUT)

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
!      K. Yessad (July 2014): NSTOP dependent calculations moved from SUMCC to SUMCCLAG.
!      J. Flemming (Jan 2014) Climate run for MACC / composition (input of emissions and dry deposition velocities)
!      F. Vana  05-Mar-2015  Support for single precision
!      ----------------------------------------------------------------

USE PARKIND1 , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOEPHY   , ONLY : YREPHY
USE YOMMCC   , ONLY : YRMCC
USE YOMCT0   , ONLY : LALLOPR
USE YOMRIP   , ONLY : YRRIP
USE YOMDYN   , ONLY : YRDYN
USE YOMGEM   , ONLY : YRGEM
USE YOMMP0   , ONLY : MYPROC, NPRINTLEV
USE YOMCOM   , ONLY : YRCOM
USE YOM_YGFL , ONLY : YGFL
USE YOMLUN   , ONLY : NULOUT

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM)               :: IOPROC, ISTEP, ITIM, IT, IC
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL    :: LLP, LLELAIV

!      ----------------------------------------------------------------

#include "inicou.intfb.h"
#include "sucom.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUMCCLAG',0,ZHOOK_HANDLE)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO, NCHEM=>YGFL%NCHEM, YCHEM=>YGFL%YCHEM, &
 & LE4ALB=>YREPHY%LE4ALB, LECURR=>YREPHY%LECURR, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & DQDT_ICE=>YRMCC%DQDT_ICE, EVAP_ICE=>YRMCC%EVAP_ICE, EVAP_TOT=>YRMCC%EVAP_TOT, &
 & LMCC03=>YRMCC%LMCC03, &
 & LMCC04=>YRMCC%LMCC04, LMCC05=>YRMCC%LMCC05, LMCCEC=>YRMCC%LMCCEC, &
 & LMCCIEC=>YRMCC%LMCCIEC, LMCCIEC_COMPO=>YRMCC%LMCCIEC_COMPO, &
 & LMCC_COMPO=>YRMCC%LMCC_COMPO, LNEMO1WAY=>YRMCC%LNEMO1WAY, &
 & LNEMOCOUP=>YRMCC%LNEMOCOUP, LNEMOLIMGET=>YRMCC%LNEMOLIMGET, &
 & LNEMOLIMPUT=>YRMCC%LNEMOLIMPUT, NCLIGC=>YRMCC%NCLIGC, &
 & NCLIGC_COMPO=>YRMCC%NCLIGC_COMPO, NCLIMR=>YRMCC%NCLIMR, &
 & NCLIMR_COMPO=>YRMCC%NCLIMR_COMPO, NCLIMTOT=>YRMCC%NCLIMTOT, &
 & NDIFC=>YRMCC%NDIFC, NDIFC_COMPO=>YRMCC%NDIFC_COMPO, NFRCPL=>YRMCC%NFRCPL, &
 & NJDCR=>YRMCC%NJDCR, NJDCR1=>YRMCC%NJDCR1, NJDCR1_COMPO=>YRMCC%NJDCR1_COMPO, &
 & NJDCR_COMPO=>YRMCC%NJDCR_COMPO, NOACOMM=>YRMCC%NOACOMM, NP1=>YRMCC%NP1, &
 & NP2=>YRMCC%NP2, NPCOMPO_1=>YRMCC%NPCOMPO_1, NPCOMPO_2=>YRMCC%NPCOMPO_2, &
 & NSTOP=>YRRIP%NSTOP, TSTEP=>YRRIP%TSTEP)

!      ----------------------------------------------------------------

!*       1.    CALCULATIONS.
!              -------------

IF (NFRCPL <= 0) THEN
  NFRCPL=NSTOP+1
  WRITE(KULOUT,*) ' IN SUMCCLAG, NFRCPL REPLACED BY : ',NFRCPL
ENDIF

LLP = NPRINTLEV >= 1.OR. LALLOPR
IF(LMCC05.AND.NFRCPL <= NSTOP) THEN
  ALLOCATE(YRCOM%OMLDTH(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'OMLDTH    ',SIZE(YRCOM%OMLDTH),SHAPE(YRCOM%OMLDTH)
  ALLOCATE(YRCOM%GTTLIN(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'GTTLIN    ',SIZE(YRCOM%GTTLIN),SHAPE(YRCOM%GTTLIN)
  ALLOCATE(YRCOM%SSTPRE(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'SSTPRE    ',SIZE(YRCOM%SSTPRE),SHAPE(YRCOM%SSTPRE)
  ALLOCATE(YRCOM%SSTMSK(NGPTOT))
  IF(LLP)WRITE(KULOUT,9) 'SSTMSK    ',SIZE(YRCOM%SSTMSK),SHAPE(YRCOM%SSTMSK)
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
!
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

  ALLOCATE(YRMCC%CLIMR(NGPTOT,ITIM,NCLIMTOT))
  YRMCC%CLIMR(:,:,:)=-999._JPRD
  IF(NPRINTLEV >= 1.OR. LALLOPR)&
   & WRITE(KULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)")&
   & 'CLIMR     ',SIZE(YRMCC%CLIMR   ),SHAPE(YRMCC%CLIMR    )  

  ALLOCATE(YRMCC%ZLAKE(NGPTOT,ITIM,2))

  ALLOCATE(YRMCC%OCEANBC(NGPTOT,2))
  WRITE(NULOUT,*) 'OCEANBC ALLOCATED'

! naj set up mechanism to read in emissions and dry deposition fields during model run for COMPO (AER AND CHEM) 
  IF (LMCC_COMPO) THEN
    IF (LMCCIEC_COMPO) THEN !THE BOUNDARY CONDITIONS (SST) ARE INTERPOLATED IN TIME
      NPCOMPO_1=1
      NPCOMPO_2=2
      ITIM=2
    ELSE !THE BOUNDARY CONDITIONS (SST) ARE NOT INTERPOLATED IN TIME
      NPCOMPO_1=1
      NPCOMPO_2=NP1
      ITIM=1
    ENDIF !END THE BOUNDARY CONDITIONS (SST) ARE INTERPOLATED IN TIME



    NCLIMR_COMPO=0
    IC=0
    IF ( NCHEM > 0 ) THEN 

      DO  IT = 1, NCHEM 
        IF (YCHEM(IT)%IGRIBSFC > 0 ) THEN
          IC=IC+1
          NCLIGC_COMPO(IC) = YCHEM(IT)%IGRIBSFC 
        ENDIF 
      ENDDO   
      DO  IT = 1, NCHEM 
        IF (YCHEM(IT)%IGRIBDV > 0 ) THEN
          IC=IC+1
          NCLIGC_COMPO(IC) = YCHEM(IT)%IGRIBDV 
        ENDIF 
      ENDDO   

    ENDIF  

    IF (NACTAERO > 0 ) THEN
       IC=IC+1
       NCLIGC_COMPO(IC) =210031
       IC=IC+1
       NCLIGC_COMPO(IC) =210032
       IC=IC+1
       NCLIGC_COMPO(IC) =210033
       IC=IC+1
       NCLIGC_COMPO(IC) =210034
       IC=IC+1
       NCLIGC_COMPO(IC) =210035
       IC=IC+1
       NCLIGC_COMPO(IC) =210036
       IC=IC+1
       NCLIGC_COMPO(IC) =210037
       IC=IC+1
       NCLIGC_COMPO(IC) =210038
       IC=IC+1
       NCLIGC_COMPO(IC) =210039
       IC=IC+1
       NCLIGC_COMPO(IC) =210052
       IC=IC+1
       NCLIGC_COMPO(IC) =210053
       IC=IC+1
       NCLIGC_COMPO(IC) =210054
       IC=IC+1
       NCLIGC_COMPO(IC) =210043
       IC=IC+1
       NCLIGC_COMPO(IC) =210040
       IC=IC+1
       NCLIGC_COMPO(IC) =210041
       IC=IC+1
       NCLIGC_COMPO(IC) =210042
    ENDIF

    NCLIMR_COMPO = IC 

    IF(NCLIMR_COMPO == 0) THEN
      NDIFC_COMPO=-999
      NJDCR_COMPO=-999
    ENDIF

    NJDCR1_COMPO=-999

! allocate communication array 
    ALLOCATE(YRMCC%CLIMRCOMPO(NGPTOT,ITIM,NCLIMR_COMPO))
    
    WRITE(KULOUT,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)")&
    & 'CLIMRCOMPO     ',SIZE(YRMCC%CLIMRCOMPO),SHAPE(YRMCC%CLIMRCOMPO)

  ENDIF ! Composition part

ENDIF  !END BOUNDARY CONDITIONS UPDATED BY ECMWF ROUTINES

CALL SUCOM (KULOUT)

! ALLOCATE LIM GET/PUT ARRAYS

IF(LNEMOLIMGET) THEN
   ALLOCATE(YRMCC%TEMPSEA(NGPTOT)); YRMCC%TEMPSEA(:)=0.0_JPRD
   ALLOCATE(YRMCC%FRACICE(NGPTOT)); YRMCC%FRACICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%TEMPICE(NGPTOT)); YRMCC%TEMPICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%ALBICE(NGPTOT));  YRMCC%ALBICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%THKICE(NGPTOT));  YRMCC%THKICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%SNTICE(NGPTOT));  YRMCC%SNTICE(:)=0.0_JPRD
ENDIF
IF(LNEMOLIMPUT) THEN
   ALLOCATE(YRMCC%TAUX_OCE(NGPTOT)); YRMCC%TAUX_OCE(:)=0.0_JPRD
   ALLOCATE(YRMCC%TAUY_OCE(NGPTOT)); YRMCC%TAUY_OCE(:)=0.0_JPRD
   ALLOCATE(YRMCC%TAUX_ICE(NGPTOT)); YRMCC%TAUX_ICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%TAUY_ICE(NGPTOT)); YRMCC%TAUY_ICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%QS___OCE(NGPTOT)); YRMCC%QS___OCE(:)=0.0_JPRD
   ALLOCATE(YRMCC%QS___ICE(NGPTOT)); YRMCC%QS___ICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%QNS__OCE(NGPTOT)); YRMCC%QNS__OCE(:)=0.0_JPRD
   ALLOCATE(YRMCC%QNS__ICE(NGPTOT)); YRMCC%QNS__ICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%DQDT_ICE(NGPTOT)); YRMCC%DQDT_ICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%EVAP_TOT(NGPTOT)); YRMCC%EVAP_TOT(:)=0.0_JPRD
   ALLOCATE(YRMCC%EVAP_ICE(NGPTOT)); YRMCC%EVAP_ICE(:)=0.0_JPRD
   ALLOCATE(YRMCC%PRCP_LIQ(NGPTOT)); YRMCC%PRCP_LIQ(:)=0.0_JPRD
   ALLOCATE(YRMCC%PRCP_SOL(NGPTOT)); YRMCC%PRCP_SOL(:)=0.0_JPRD

   ALLOCATE(YRMCC%RUNOFF(NGPTOT),YRMCC%OCERUNOFF(NGPTOT))
   YRMCC%RUNOFF(:) = 0.0_JPRD
   YRMCC%OCERUNOFF(:) = 0.0_JPRD
   ALLOCATE(YRMCC%TCC_OCE(NGPTOT),YRMCC%LCC_OCE(NGPTOT))
   YRMCC%TCC_OCE(:) = 0.0_JPRD
   YRMCC%LCC_OCE(:) = 0.0_JPRD
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!      ----------------------------------------------------------------

!*       2.    PREPARES SIGNAL FOR OCEAN COUPLER.
!              ----------------------------------

! With OASIS, IOPROC must be 1.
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

!      ----------------------------------------------------------------

!*       3.    PRINTINGS.
!              ----------

WRITE(UNIT=KULOUT,FMT='('' Printings for module YOMMCC done in SUMCCLAG '')')

WRITE(UNIT=KULOUT,FMT='('' NFRCPL = '',I6)') NFRCPL

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUMCCLAG',1,ZHOOK_HANDLE)
END SUBROUTINE SUMCCLAG
