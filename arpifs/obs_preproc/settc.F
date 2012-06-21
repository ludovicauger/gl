      SUBROUTINE SETTC

!**** SUBROUTINE SETTC - SETUP FOR TIME CORRELATED OBSERVATION ERRORS

!          HEIKKI JARVINEN AND ERIK ANDERSSON, ECMWF 25/MAY/1997

!*    PURPOSE
!     -------

!        SET UP TABLES TO BE USED IN THE CALCULATION OF THE COST FUNCTION
!     FOR THE SYNOP AND DRIBU OBSERVATIONS FOR WHICH THE OBSERVATION ERRORS
!     ARE CORRELATED IN TIME.

!**   INTERFACE
!     ---------

!     ***CALL SETTC

!        SETTC IS CALLED BY SUOBS

!**   EXTERNALS
!     ---------

!*    METHOD
!     ------

!**   MODIFICATIONS
!     -------------
!     Sami Saarinen 980224 - Calls to the new (multi-)keysort added

!     ------------------------------------------------------------------


      USE YOMDIMO  , ONLY : NOBTOT   ,NACTIM   ,NOBFNUM
      USE YOMCT0   , ONLY : LMESSP
      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1   ,MOBPNT
      USE YOMCMDDR , ONLY : NCD1NSY  ,NCD1NDB
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMONM   ,NCMOTP   ,
     &            NCMOCH   ,NCMDAT   ,NCMETM   ,NCMNLV   ,NCMSID   ,
     &            NCMLAT   ,NCMLON   ,NCDTBP   ,NCDTOC   ,NARETBP  ,
     &            NARETOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFGC1  ,NCMFGC2
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCOCTP , ONLY : NSYNOP   ,NSHSCD   ,NABSCD   ,NSHRED   ,
     &            NATSHS   ,NDRIBU
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMSCREE , ONLY : NAMBPL   ,CAMBPL
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMANCS  , ONLY : NMDI     ,RMDI
      USE YOMCOSJO , ONLY : NVAR     ,NTCOBS   ,NTCLOC   ,LTC      ,
     &            NTCOFF   ,NTCABN_L ,NTCOPT_L ,NTCDPT_L ,
     &            NTCOWN   ,NTCTIM   ,NTCVOI   ,RTCNDP   ,RTCAQC   ,
     &            RTCLQC   ,NTCONM_L ,NTCIXG_L ,NTCOBS_L ,LVARQCG
      USE YOMCOSJO1, ONLY : FJO
      USE ecsort   , ONLY : keysort

      IMPLICIT NONE

#include "fcobs.h"

! LOCAL ARRAYS
      INTEGER IGLSYN(5)
      integer mkey(2)
      CHARACTER(LEN=8) CLSTID

      REAL,    ALLOCATABLE :: ZLOARR (:,:)
      REAL,    ALLOCATABLE :: ZGLARR (:,:)
      INTEGER, ALLOCATABLE :: IXCORO (:)
! LOCAL SCALARS
      REAL ZAQC,ZLQC
      INTEGER IREFAN,ILOSYN,IABNOB,ICURPO,IOBTYP,ICMOCH,ICDTYP
     &       ,IAREA,ISOBTY,INLV,IPOS,IBLN,ICHP,ICHZ,ILEV,ICMVNM
     &       ,IOBDAT,IOBTIM,IVOI,ITMN,IDIMLO,IREFOBS,IDIMGL,IPOSD
     &       ,IPOWN,IPONM,IPAQC,IPLQC,IPRFT
     &       ,IPABN,IPOPT,IPDPT,IPSTID,IPVOI
     &       ,I_OUT,IKEY,ISHIFT,IC,IXDIM,IY,IX,INCORO,IXGL,IXGLL,IXL
     &       ,JOBS,J,JNLV,J1,J2,JC
      integer iret, isize
      LOGICAL LLPSORZ

      INTERFACE GLOBAL
#include "int_global.h"
#include "real_global.h"
      END INTERFACE
      INTERFACE COLLECT
#include "int_collect.h"
#include "real_collect.h"
      END INTERFACE

!*
!     ------------------------------------------------------------------

!*       0.    INITIALIZATION
!              --------------

!*          0.1   NUMBER OF TIME CORRELATED DATA IS SET TO ZERO

      IF(.NOT.LTC) RETURN
      WRITE(NULOUT,'('' *** SETUP TIME CORRELATION OF OBS.ERRORS '')')

!*          0.2   DEFINE POINTERS FOR FIRST DIMENSION OF ZLOARR

      IPOWN=1
      IPONM=2
      IPAQC=3
      IPLQC=4
      IPRFT=5
      IPABN=6
      IPOPT=7
      IPDPT=8
      IPSTID=9
      IPVOI=10

!*          0.3   ALLOCATE/INITIALIZE THE LOCAL ARRAY

      ITMN = MAX(IPOWN,IPONM,IPAQC,IPLQC,IPRFT,IPABN,IPOPT
     &          ,IPDPT,IPSTID,IPVOI)
      IDIMLO = MOBDD1(NCD1NSY,NOBFNUM) + MOBDD1(NCD1NDB,NOBFNUM)
      IDIMLO = MAX(IDIMLO,1)
      ALLOCATE(ZLOARR(ITMN,IDIMLO))
      WRITE(NULOUT,9990) 'ZLOARR   ',SIZE(ZLOARR   ),SHAPE(ZLOARR   )
      ZLOARR(:,:) = RMDI

!*          0.4   ANALYSIS REFERENCE TIME

      CALL REFTIM(NANDAT,NANTIM,IREFAN)
!*
!     ------------------------------------------------------------------

!*       1.       COLLECT ALL SYNOP/DRIBU REPORTS FROM LOCAL CMA
!                 ----------------------------------------------
!*
!           1.1   LOOP OVER THE OBSERVATIONS, THIS INCLUDES ALL TIMESLOTS

      ILOSYN = 0
      OBS_LOOP1: DO JOBS = 1, NOBTOT
!*
!           1.2   SELECT OBSERVATION TYPES (SYNOP AND DRIBU)

        IABNOB = JOBS
        ICURPO = MOBPNT(IABNOB)
        IOBTYP = INTREA(ROBSAR(ICURPO+NCMOTP))
        IF(IOBTYP.NE.NSYNOP .AND. IOBTYP.NE.NDRIBU) CYCLE OBS_LOOP1

!*          1.3   CONVERT STATION ID TO CHARACTER

        CALL RTOC(ROBSAR(ICURPO+NCMSID),CLSTID,8)

!*          1.4   SHIP SYNOP REPORTS
!                 - IGNORE FOR AMBIGUOUS PLATFORMS

        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
        IF(IOBTYP.EQ.NSYNOP) THEN
          IF(ICDTYP.EQ.NSHSCD .OR. ICDTYP.EQ.NABSCD  .OR.
     &       ICDTYP.EQ.NSHRED .OR. ICDTYP.EQ.NATSHS) THEN
            DO J = 1, NAMBPL
              IF(CLSTID.EQ.CAMBPL(J)) CYCLE OBS_LOOP1
            ENDDO
          ENDIF
        ENDIF

!*          1.5   FIND SURFACE PRESSURE OR GEOPOTENTIAL HEIGHT
!*                DISREGARD PASSIVE DATA AND THOSE DATA NOT TO BE USED
!*                I.E. ICHx < 0. ALLOW ONLY ONE DATUM PER REPORT.

        IAREA  = IBITS(ICMOCH,NARETBP,NARETOC)
        ISOBTY = 1
        INLV   = INTREA(ROBSAR(ICURPO+NCMNLV))
        IPOS   = ICURPO + INTREA(ROBSAR(ICURPO+NCMHLN))
        IBLN   = INTREA(ROBSAR(ICURPO+NCMBLN))
        ICHP   = INT(FJO(2,IOBTYP,ISOBTY,NVAR(16),IAREA))
        ICHZ   = INT(FJO(2,IOBTYP,ISOBTY,NVAR( 8),IAREA))
        LLPSORZ=.FALSE.
        DAT_LOOP1: DO JNLV = 1, INLV
          ILEV = IPOS+(JNLV-1)*IBLN
          ICMVNM = INTREA(ROBSAR(ILEV+NCMVNM))
          IF(ICMVNM.EQ.NVNUMB(47) .OR. ICMVNM.EQ.NVNUMB( 3)) THEN
            IF(ICMVNM.EQ.NVNUMB(47) .AND. ICHP.LT.0) CYCLE DAT_LOOP1
            IF(ICMVNM.EQ.NVNUMB( 3) .AND. ICHZ.LT.0) CYCLE DAT_LOOP1
            IF(LLPSORZ) THEN
              CALL ABOR1('SETTC: >1 PS/Z DATUM')
            ELSE
              ZAQC=ROBSAR(ILEV+NCMFGC1)
              ZLQC=ROBSAR(ILEV+NCMFGC2)
              LLPSORZ=.TRUE.
              IPOSD=ILEV
            ENDIF
          ENDIF
        ENDDO DAT_LOOP1
        IF(.NOT.LLPSORZ) CYCLE OBS_LOOP1

!*          1.6   INCLUDE THIS REPORT

        ILOSYN = ILOSYN + 1
        ZLOARR(IPOWN,ILOSYN) = REAINT(NPRCIDS(MYPROC))
        ZLOARR(IPONM,ILOSYN) = ROBSAR(ICURPO+NCMONM)
        ZLOARR(IPAQC,ILOSYN) = ZAQC
        ZLOARR(IPLQC,ILOSYN) = ZLQC
        IOBDAT = INTREA(ROBSAR(ICURPO+NCMDAT))
        IOBTIM = INTREA(ROBSAR(ICURPO+NCMETM))
        CALL REFTIM(IOBDAT,IOBTIM,IREFOBS)
        ZLOARR(IPRFT,ILOSYN) = REAINT(IREFOBS)
        ZLOARR(IPABN,ILOSYN) = REAINT(IABNOB)
        ZLOARR(IPOPT,ILOSYN) = REAINT(ICURPO)
        ZLOARR(IPDPT,ILOSYN) = REAINT(IPOSD)
        READ(CLSTID(1:8),'(A8)') ZLOARR(IPSTID,ILOSYN)
        IVOI=IOBTYP*1000+ICDTYP
        ZLOARR(IPVOI,ILOSYN) = REAINT(IVOI)
        IF(IOBTYP.GE.10 .OR. ICDTYP.GE.1000)
     &      CALL ABOR1('SETTC: IVOI UN-PACKABLE')

!*          1.7    CLOSE THE LOOP OVER CURRENT SET

      ENDDO OBS_LOOP1
!*
!     ------------------------------------------------------------------

!        2.       COLLECT AND DISTRIBUTE THE LOCAL ARRAYS
!                 ---------------------------------------

!*          2.1   SUM GLOBALLY THE ARRAY LENGTHS

      IF(LMESSP) THEN
        IGLSYN(:) = 0
        IGLSYN(1) = ILOSYN
        CALL GLOBAL('SUM',NULOUT,IGLSYN,1,-1)
        IDIMGL = IGLSYN(1)
      ELSE
        IDIMGL = ILOSYN
      ENDIF
      IF(IDIMGL.EQ.0) GOTO 900


!*          2.2   ALLOCATE/INITIALIZE THE GLOBAL ARRAY

      ALLOCATE(ZGLARR(ITMN,IDIMGL))
      WRITE(NULOUT,9990) 'ZGLARR   ',SIZE(ZGLARR   ),SHAPE(ZGLARR   )
      ZGLARR(:,:) = RMDI

!*          2.3   SUBSTITUTE WITH THE LOCAL CONTRIBUTION

      DO J1 = 1, ITMN
        DO J2 = 1, ILOSYN
          ZGLARR(J1,J2) = ZLOARR(J1,J2)
        ENDDO
      ENDDO

!*          2.4   COLLECT THE GLOBAL ARRAY

      IF(LMESSP) THEN
        IF(SIZE(ZGLARR).GT.0) THEN
          I_OUT = ILOSYN
          CALL COLLECT(NULOUT,ZGLARR,ITMN,IDIMGL,0,I_OUT,-1)
        ENDIF
      ENDIF

!*          2.5   SORT USING UNIQUE OBSERVATION SEQUENCE NUMBER
!*                SORT ONCE AGAIN USING STATION ID THIS TIME

!      IKEY = IPONM
!      CALL KEYSORT(NULOUT,IKEY,ZGLARR,ITMN,IDIMGL)
!      IKEY = IPSTID
!      CALL KEYSORT(NULOUT,IKEY,ZGLARR,ITMN,IDIMGL)

      mkey(1) = IPSTID
      mkey(2) = IPONM
      isize = IDIMGL
      CALL KEYSORT(iret, ZGLARR, isize,
     &             multikey=mkey, transposed=.TRUE.)

!*          2.6   PREPARE NEW SORTING KEY, WHICH IS A COMBINATION OF
!*                STATION ID, OBS-TYPE AND CODE TYPE.

      ISHIFT=10000
      IC=1
      ZGLARR(IPVOI,1)=REAINT(IC*ISHIFT+INTREA(ZGLARR(IPVOI,1)))
      DO J = 2, IDIMGL
        IF(ZGLARR(IPSTID,J).NE.ZGLARR(IPSTID,J-1)) THEN
          IC=IC+1
        ENDIF
        ZGLARR(IPVOI,J)=REAINT(IC*ISHIFT+INTREA(ZGLARR(IPVOI,J)))
      ENDDO
      WRITE(NULOUT,*) ' SETTC: THERE ARE ',IC,' DIFFERENT ST-ID'

      IKEY = IPVOI
      isize = IDIMGL
      CALL KEYSORT(iret, ZGLARR, isize,
     &             key=IKEY, transposed=.TRUE.)

!*
!     ------------------------------------------------------------------

!        3.       FIND OUT THE NUMBER OF CORRELATED OBSERVATIONS
!                 ----------------------------------------------

!*          3.0   INITIALIZE

      ALLOCATE(IXCORO(IDIMGL))
      WRITE(NULOUT,9990) 'IXCORO   ',SIZE(IXCORO   ),SHAPE(IXCORO   )

      IXDIM = 0
      IY = 1
      IX = 1
      INCORO=1
      IXCORO(1)=1

!*          3.1   SELECT THE GROUPS OF STATIONS BASED ON THEIR
!*                IDENTIFIER, OBS TYPE AND CODE TYPE
!*                REQUIRE THAT THERE ARE AT LEAST 2 OF THE SAME

      DO J = 2, IDIMGL
        INCORO=INCORO+1

        IF(ZGLARR(IPVOI,J).EQ.ZGLARR(IPVOI,J-1)) THEN
          IY = IY + 1
          IF(IY.GT.NACTIM) THEN
            WRITE(CLSTID(1:8),'(A8)') ZGLARR(IPSTID,J)
            WRITE(NULERR,*) ' SETTC WARNING: (ERIK will be interested) '
     &               ,IY,CLSTID(1:8),J
     &               ,INTREA(ZGLARR(IPVOI,J))
     &               ,INTREA(ZGLARR(IPRFT,J))-IREFAN
!          Reset to NACTIM rather than ABORT!
!          There should never be more than NACTIM data of the same 
!          type and station id. There have, however, been two cases that
!          did abort. It was in both cases due to a buoy reporting from
!          two different locations. METAPS checks are supposed to spot
!          this kind of problem if there are semi-continuous time-series
!          of the bouy in the past. When that is not the case, the check
!          may pass both locations to the screening. And the sreening 
!          redundancy check won't spot the problem.
!          By setting IY=NACTIM we make those extra data be used in analysis
!          without serial correlation. No big deal, if not too frequent.
!EA         CALL ABOR1('SETTC: IY.GT.NACTIM')
            IY=NACTIM
!          Take the previous one off the list.
            INCORO=INCORO-1 
          ENDIF
        ELSE
!          A minimum of two is required, to get an entry on the list.
          IF(IY.GE.2) THEN
            IX = IX + 1
          ELSE
!          Take the previous (single) one off the list.
            INCORO=INCORO-1 
          ENDIF
          IY = 1
        ENDIF
        IXCORO(INCORO)=J
      ENDDO

      IF(IY.GE.2) THEN
        IXDIM=IX
      ELSE
        INCORO=INCORO-1 
        IXDIM=IX-1
      ENDIF

      NTCOBS=INCORO
      NTCLOC=IXDIM
      WRITE(NULOUT,'('' *** SETTC: TIME CORR COUNTERS '')')
      WRITE(NULOUT,'(''     - NTCLOC '',I6)') NTCLOC
      WRITE(NULOUT,'(''     - NTCOBS '',I6)') NTCOBS
      IF(NTCLOC.EQ.0) GOTO 500

!*          3.2    ALLOCATE TIME CORR ARRAYS

!*            3.2.1    A COUNTER ARRAY
      ALLOCATE(NTCOFF(NTCLOC))
      WRITE(NULOUT,9990) 'NTCOFF   ',SIZE(NTCOFF   ),SHAPE(NTCOFF   )

!*            3.2.6    OWNER PROCESSOR
      ALLOCATE(NTCOWN(NTCOBS))
      WRITE(NULOUT,9990) 'NTCOWN   ',SIZE(NTCOWN   ),SHAPE(NTCOWN   )

!*            3.2.7    REFERENCE TIME (In minutes)
      ALLOCATE(NTCTIM(NTCOBS))
      WRITE(NULOUT,9990) 'NTCTIM   ',SIZE(NTCTIM   ),SHAPE(NTCTIM   )

!*            3.2.8    NORMALIZED DEPARTURES (PRESSURE OR GEOPOTENTIAL)
      ALLOCATE(RTCNDP(NTCOBS))
      WRITE(NULOUT,9990) 'RTCNDP   ',SIZE(RTCNDP   ),SHAPE(RTCNDP   )

!*            3.2.9    PROBABILITY OF GROSS ERROR, VARQC
      ALLOCATE(RTCAQC(NTCLOC))
      WRITE(NULOUT,9990) 'RTCAQC   ',SIZE(RTCAQC   ),SHAPE(RTCAQC   )

!*            3.2.10   RANGE OF POSSIBLE VALUES, VARQC
      ALLOCATE(RTCLQC(NTCLOC))
      WRITE(NULOUT,9990) 'RTCLQC   ',SIZE(RTCLQC   ),SHAPE(RTCLQC   )

!*            3.2.11   VARIOUS OBSERVATION INFORMATIONS
      ALLOCATE(NTCVOI(NTCOBS))
      WRITE(NULOUT,9990) 'NTCVOI   ',SIZE(NTCVOI   ),SHAPE(NTCVOI   )

!*            3.2.12   INITIALIZE THE ARRAYS
      NTCOFF(:) = NMDI
      NTCOWN(:) = NMDI
      NTCTIM(:) = NMDI
      RTCNDP(:) = RMDI
      RTCAQC(:) = RMDI
      RTCLQC(:) = RMDI
      NTCVOI(:) = NMDI
!*
!     ------------------------------------------------------------------

!        4.       FILL THE ARRAYS AS FAR AS POSSIBLE AT THIS STAGE
!                 ------------------------------------------------

!*          4.1   SELECT THE GROUPS OF STATIONS BASED ON THEIR IDENTIFIER

      IX=1
      IXGL=IXCORO(1)
      NTCOFF(IX) = 1
      RTCAQC(IX) = ZGLARR(IPAQC,IXGL)
      RTCLQC(IX) = ZGLARR(IPLQC,IXGL)
      DO JC = 2, NTCOBS
        IXGL=IXCORO(JC)
        IXGLL=IXCORO(JC-1)

        IF(ZGLARR(IPVOI,IXGL).NE.ZGLARR(IPVOI,IXGLL)) THEN
          IX=IX+1
          NTCOFF(IX) = JC
          RTCAQC(IX) = ZGLARR(IPAQC,IXGL)
          RTCLQC(IX) = ZGLARR(IPLQC,IXGL)
        ENDIF
      ENDDO

      IF(IX.NE.NTCLOC) THEN
        WRITE(NULERR,*) ' WRONG IX,NTCLOC: ',IX,NTCLOC
        CALL ABOR1('SETTC: WRONG IX COUNTER')
      ENDIF

      DO JC = 1, NTCOBS
        IXGL=IXCORO(JC)
        NTCOWN(JC) = INTREA(ZGLARR(IPOWN,IXGL))
        NTCVOI(JC) = INTREA(ZGLARR(IPVOI,IXGL))
        NTCTIM(JC) = INTREA(ZGLARR(IPRFT,IXGL))
      ENDDO

!*          4.2   CHECK NOTHING IS MISSING

      IF(LVARQCG) THEN
        IF(ANY(RTCAQC(:).EQ.RMDI) .OR. ANY(RTCLQC(:).EQ.RMDI)) THEN
          WRITE(NULERR,*) ' SETTC: A MISSING OR L MISSING: '
     S        ,COUNT(RTCAQC(:).EQ.RMDI),COUNT(RTCLQC(:).EQ.RMDI)
          CALL ABOR1('SETTC: A-MISSING OR L-MISSING')
        ENDIF
      ENDIF
      IF(ANY(NTCOWN(:).EQ.NMDI)) THEN
        WRITE(NULERR,*) ' SETTC: Some NTCOWN MISSING: '
     S      ,COUNT(NTCOWN(:).EQ.NMDI)
        CALL ABOR1('SETTC: Some NTCOWN MISSING')
      ENDIF

!*          4.3   ARRAYS LOCAL TO EACH PE
!                 HOW MANY TIME CORR. DATA BELONG TO THIS PE?
!                 FOR ARRAYS RELATED TO ROBSAR ACCESS

      NTCOBS_L=COUNT(NTCOWN(:).EQ.NPRCIDS(MYPROC))

!*            4.3.1    INDICES TO GLOBAL NTCxxx-ARRAYS
      ALLOCATE(NTCIXG_L(NTCOBS_L))
      WRITE(NULOUT,9990) 'NTCIXG_L ',SIZE(NTCIXG_L),SHAPE(NTCIXG_L)
      NTCIXG_L(:) = NMDI

!*            4.3.2    UNIQUE OBSERVATION SEQUENCE NUMBERS
      ALLOCATE(NTCONM_L(NTCOBS_L))
      WRITE(NULOUT,9990) 'NTCONM_L ',SIZE(NTCONM_L),SHAPE(NTCONM_L)
      NTCONM_L(:) = NMDI

!*            4.3.3      ABSOLUTE OBSERVATION NUMBER
      ALLOCATE(NTCABN_L(NTCOBS_L))
      WRITE(NULOUT,9990) 'NTCABN_L ',SIZE(NTCABN_L),SHAPE(NTCABN_L)
      NTCABN_L(:) = NMDI

!*            4.3.4    OBSERVATION POINTER
      ALLOCATE(NTCOPT_L(NTCOBS_L))
      WRITE(NULOUT,9990) 'NTCOPT_L ',SIZE(NTCOPT_L),SHAPE(NTCOPT_L)
      NTCOPT_L(:) = NMDI

!*            4.3.5    DATUM POSITION POINTER
      ALLOCATE(NTCDPT_L(NTCOBS_L))
      WRITE(NULOUT,9990) 'NTCDPT_L ',SIZE(NTCDPT_L),SHAPE(NTCDPT_L)
      NTCDPT_L(:) = NMDI

!*          4.4   FILL LOCAL ARRAYS
      IXL=0
      DO JC = 1, NTCOBS
        IF(NTCOWN(JC).EQ.NPRCIDS(MYPROC)) THEN
          IXGL=IXCORO(JC)
          IXL=IXL+1
          NTCIXG_L(IXL)=JC
          NTCONM_L(IXL)=INTREA(ZGLARR(IPONM,IXGL))
          NTCABN_L(IXL)=INTREA(ZGLARR(IPABN,IXGL))
          NTCOPT_L(IXL)=INTREA(ZGLARR(IPOPT,IXGL))
          NTCDPT_L(IXL)=INTREA(ZGLARR(IPDPT,IXGL))
        ENDIF
      ENDDO

!*          4.5   CHECK NOTHING IS MISSING
      IF(IXL.NE.NTCOBS_L) THEN
        WRITE(NULERR,*) ' WRONG IXL,NTCOBS_L: ',IXL,NTCOBS_L
        CALL ABOR1('SETTC: WRONG IXL COUNTER')
      ENDIF
      IF(ANY(NTCABN_L(:).EQ.NMDI)) THEN
        WRITE(NULERR,*) ' WRONG MISSING: ',COUNT(NTCABN_L(:).EQ.NMDI)
        CALL ABOR1('SETTC: NTCABN_L MISSING')
      ENDIF

!*
!     ------------------------------------------------------------------

!*       5.    TERMINATE
!              ---------
 500  CONTINUE

!*          5.1   DEALLOCATE THE LOCAL ARRAYS

      DEALLOCATE(ZGLARR)
      WRITE(NULOUT,9991) 'ZGLARR   ',myproc
      DEALLOCATE(IXCORO)
      WRITE(NULOUT,9991) 'IXCORO   ',myproc
  900 CONTINUE
      DEALLOCATE(ZLOARR)
      WRITE(NULOUT,9991) 'ZLOARR   ',myproc

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED on Proc',I8)

!*          5.2   RETURN

      RETURN
      END SUBROUTINE SETTC
