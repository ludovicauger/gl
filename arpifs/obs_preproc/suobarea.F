      SUBROUTINE SUOBAREA(KOBTOT,KOFFTOT)

!**** *SUOBAREA* - Set up AREA in CMA-file

!     Purpose.
!     -------
!           Assign each observation to an 'AREA' and store the value
!     in CMA. The sub-division into areas is done in different ways
!     for different observation types. For most types, AREA can be one of
!     three latitude bands. For satellite observations AREA may depend
!     on land/sea mask and sea-ice boundary. Sea-ice is determined from
!     Ts (surface temperature) of the background-field.

!**   Interface.
!**   ---------
!**   *CALL* * SUOBAREA *
!**         The common YOMOBA is an implicit INPUT and OUTPUT of SUOBAREA.

!     Author: Erik Andersson
!     Date  : 92-03-04

!     Modifications
!     -------------
!     EA920622 - Introduce SATEM and SSM/I
!     Heikki Jarvinen  15/Sep/95  New CMA- file format
!     E.Andersson 960201 : Incorporating Scat in SURFACEO
!     E.Andersson 960304 : Merging TOVS DZ and PWC with RAD-reports
!     E.Andersson 960806 : TOVS AREA has to be reset on each processor
!     E.Andersson 961017 : TOVS data usage managed through blacklist
!     E.Andersson 970108 : Prepare for RTOVS
!     E.Andersson 970214 : Additional SATOB sat id numbers
!     Rose Munro  971126 : Modify to accomodate multiple satellite
!                          series, id's and later subtypes
!     JN.Thepaut  971113 : Setup for CANARI
!     R.Randriamampianina: 970417 : 3DVAR ALADIN

!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCST   , ONLY : RTT
      USE YOMANCS  , ONLY : RDEGREES ,RMDI
      USE YOMCT0   , ONLY : NCONF    ,LSIMUL   ,LSCREEN  ,LELAM    ,
     &            LCANARI
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCOCTP , ONLY : NSATOB   ,NSATEM   ,NSTMCD   ,NGTHR1   ,
     &                      NGTHR2   ,NGTHRB   ,NSSMI
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMOTP   ,NCMOCH   ,NCMSID   ,NCMLAT   ,
     &            NCDTBP   ,NCDTOC   ,NINSTBP  ,NINSTOC  ,NRETTBP  ,
     &            NRETTOC  ,NARETBP  ,NARETOC  ,NCMTLA
      USE YOMCTOBS , ONLY : ECLSMA
      USE YOMTVRAD , ONLY : CIDSAT   ,CIDSATS  ,
     &                      MNSERIES  ,MNSATID   ,MNSUBTYPE ,
     &                      MKSERIES  ,MKSATID   ,MKSUBTYPE ,
     &                      MBSATID   ,MBSUBTYPE
      USE YOMMVO   , ONLY : GSSTS

      IMPLICIT LOGICAL (L)

      CHARACTER(LEN=8) CLSATNB
      LOGICAL LLAND

! Add counter variables and functions to accomodate transition
! from multiple satellite series, id's and subtypes to ISAT.
! Current limit on ISAT is NMXAREA = 10

      INTEGER :: IDESCRIPTOR(3)
      INTEGER :: JISERIES, JISATID, JISUBTYPE
      INTEGER :: ISERIES_INDEX, ISATID_INDEX, ISUBTYPE_INDEX
      INTEGER :: ICMA_ID, ISAT, ICOEF

      LOGICAL :: LLFOUND

#include "fcobs.h"

!     -------------------------------------------------------------
!*       1. INITIALIZE
!*          ----------
       IF ( LCANARI) NTSLOTNO=1
!*       1.1   30 degrees in radiance. Melting of sea-ice.
      I20DEG=2000
      ZSEAICE=RTT-1.7
!*       1.2   INDEX TO SAY THAT SOME OBSERVATION HAS NOT BEEN
!*             ALLOCATED AN 'AREA'
      IAREAD=0
!     -------------------------------------------------------------
!*       2. Loop CMA observation array
!           --------------------------
!*          2.1   Start loop over CMA
      IOBTOT = KOBTOT
      IOFFTOT = KOFFTOT
      OBS_LOOP: DO JOBS = IOFFTOT+1,IOFFTOT+IOBTOT
        ICURPO = MOBPNT(JOBS)
        IF (.NOT.LELAM.OR.ROBSAR(ICURPO+NCMTLA).NE.RMDI) THEN
!*          2.1.1 CHECK IF AREA ALREADY DEFINED (FOR REUSED OBS. FLES)
!*                                    redundend, iarea is overwritten in
!            preob-verification-mode (postprocessor of cmafiles). Therefore
!                                     reestablish the satellite identifiers.
          ICMOCH   = INTREA(ROBSAR(ICURPO+NCMOCH))
          IAREAAUX = IBITS(ICMOCH, NARETBP, NARETOC )
          ICDTYPE  = IBITS(ICMOCH, NCDTBP , NCDTOC )
          ITYPE    = INTREA(ROBSAR(ICURPO+NCMOTP))
          LLTOVS   = ITYPE.EQ.NSATEM .AND. ICDTYPE.NE.NSSMI
          IF(IAREAAUX.NE.0 .AND. .NOT. LSIMUL) THEN
            IF ( LECMWF ) THEN
              IAREAD = IAREAD + 1
              IF(.NOT.LLTOVS) CYCLE OBS_LOOP
            ENDIF
          ENDIF
          CALL RTOC(ROBSAR(ICURPO+NCMSID),CLSATNB,8)
!*   SATOB
!    IAREA=1 : METEOSAT
!    IAREA=2 : INSAT
!    IAREA=3 : HIMAWARI
!    IAREA=4 : GOES
!    IAREA=5 : un-identified  !!!
        IF(ITYPE.EQ.NSATOB) THEN
          IF(CLSATNB(6:6).EQ.'0') THEN
            IAREA=1
          ELSEIF(CLSATNB(6:6).EQ.'4') THEN
            IAREA=2
          ELSEIF(CLSATNB(6:6).EQ.'1') THEN
            IAREA=3
          ELSEIF(CLSATNB(6:6).EQ.'2') THEN
            IAREA=4
          ELSE
            IAREA=5
          ENDIF
!*   SATEM - TOVS RADIANCES, AND THICKNESSES AND PWC AND ALSO SSMI
        ELSEIF(ITYPE.EQ.NSATEM .AND.
     &   (ICDTYPE.EQ.NGTHR1 .OR. ICDTYPE.EQ.NGTHR2 .OR.
     &    ICDTYPE.EQ.NGTHRB .OR. ICDTYPE.EQ.NSSMI) ) THEN

          READ(CLSATNB,*)ICMA_ID

          LLFOUND = .FALSE.
          SERIES_LOOP: DO JISERIES = 1, MNSERIES
            SATID_LOOP: DO JISATID = 1, MNSATID(JISERIES)

              IF ((ICMA_ID == MKSATID(JISERIES,JISATID)) .OR.
     &            (ICMA_ID == MBSATID(JISERIES,JISATID))) THEN

                LLFOUND = .TRUE.
                IDESCRIPTOR(1) = MKSERIES(JISERIES)
                IDESCRIPTOR(2) = MKSATID(JISERIES,JISATID)
                ISERIES_INDEX  = JISERIES
                ISATID_INDEX   = JISATID

                SUBTYPE_LOOP: DO JISUBTYPE = 1, MNSUBTYPE(JISERIES)
                  IF (IDESCRIPTOR(1) == 1) THEN      ! Only TOVS/RTOVS/TOVS 1B so far
                    IF (ICDTYPE.EQ.NGTHR2) THEN      ! TOVS
                      IDESCRIPTOR(3) = 1
                      ISUBTYPE_INDEX = 1
                    ELSE IF (ICDTYPE.EQ.NGTHR1) THEN ! RTOVS
                      IDESCRIPTOR(3) = 2 
                      ISUBTYPE_INDEX = 2
                    ELSE IF (ICDTYPE.EQ.NGTHRB) THEN ! TOVS 1B
                      IDESCRIPTOR(3) = 3 
                      ISUBTYPE_INDEX = 3
                    END IF
                  ELSE
                    IDESCRIPTOR(3) = MKSUBTYPE(JISERIES,JISUBTYPE)
                    ISUBTYPE_INDEX = 1
                  END IF
                END DO SUBTYPE_LOOP

                CALL TRANSLATE_ID(MNSERIES,MNSERIES,MNSATID,MNSUBTYPE,
     &          MKSERIES,ISERIES_INDEX,ISATID_INDEX,ISUBTYPE_INDEX,
     &          ISAT,ICOEF)

              END IF
              IF (LLFOUND) EXIT SERIES_LOOP

            END DO SATID_LOOP
          END DO SERIES_LOOP

          IF (.NOT.(LLFOUND)) THEN
            WRITE(NULOUT,*) ' WRONG SAT ID IN SUOBAREA (1): ',
     &      CLSATNB
            CALL FLUSH(NULOUT)
            CALL ABOR1('SUOBAREA: WRONG SAT ID (1) ')
          ELSE IF (LLFOUND) THEN
            IAREA = ISAT
          END IF
!*   SATEM - SSMI PWC
!*      ELSEIF(ITYPE.EQ.NSATEM .AND. ICDTYPE.EQ.NSSMI) THEN
!*        IPOSM = MAPOMM(JOBS)
!*        IABNO = JOBS
!*        ZTS=GSSTS(IPOSM)
!*        LLAND=ECLSMA(IABNO).GE.0.2 .OR. ZTS.LT.ZSEAICE

!*        IF(LLAND) THEN
!*          IAREA = 5
!*        ELSE
!*          IAREA = 1
!*        ENDIF

!*   SATEM - THICKNESSES AND PWC .... only for TOVS

        ELSEIF(ITYPE.EQ.NSATEM) THEN
!
          IF(LECMWF)THEN
            IABNO = JOBS
            LLAND=ECLSMA(IABNO).GE.0.2
            IF(CLSATNB.EQ.CIDSAT(1,1) .OR. CLSATNB.EQ.CIDSAT(1,2)
     &       .OR. CLSATNB.EQ.CIDSATS(1)) THEN
              ISAT=1
            ELSEIF(CLSATNB.EQ.CIDSAT(2,1) .OR. CLSATNB.EQ.CIDSAT(2,2)
     &       .OR. CLSATNB.EQ.CIDSATS(2)) THEN
              ISAT=2
            ELSEIF( LSCREEN .OR. CLSATNB.EQ.CIDSATS(3) ) THEN
              ISAT=3
            ELSE
              WRITE(NULOUT,*) ' WRONG SAT ID IN SUOBAREA (2): ',CLSATNB
     &         ,((CIDSAT(J1,J2),J1=1,2),J2=1,2)
     &         ,CIDSATS(1),CIDSATS(2),CIDSATS(3)
              CALL FLUSH(NULOUT)
              CALL ABOR1('SUOBAREA: WRONG SAT ID (2)')
            ENDIF
            IAREA=ISAT
!
          ELSEIF(.NOT.LCANARI)THEN
!
            IPOSM = MAPOMM(JOBS)
            IABNO = JOBS
            LLAND=ECLSMA(IABNO).GE.0.2
            CALL RTOC(ROBSAR(ICURPO+NCMSID),CLSATNB,8)

            IF(CLSATNB.EQ.CIDSAT(1,1) .OR. CLSATNB.EQ.CIDSAT(1,2)
     &                                .OR. CLSATNB.EQ.CIDSATS(1)) THEN
              ISAT=1
            ELSEIF(CLSATNB.EQ.CIDSAT(2,1) .OR. CLSATNB.EQ.CIDSAT(2,2)
     &       .OR. CLSATNB.EQ.CIDSATS(2)) THEN
              ISAT=2
            ELSEIF(CLSATNB.EQ.CIDSAT(3,1) .OR. CLSATNB.EQ.CIDSAT(3,2)
     &                                  .OR. CLSATNB.EQ.CIDSATS(3)) THEN
              ISAT=3
            ELSEIF(CLSATNB.EQ.CIDSAT(4,1) .OR. CLSATNB.EQ.CIDSAT(4,2)
     &                                  .OR. CLSATNB.EQ.CIDSATS(4)) THEN
              ISAT=4
            ELSEIF( LSCREEN .OR. CLSATNB.EQ.CIDSATS(5) ) THEN
              ISAT=5
            ELSE
              WRITE(NULOUT,*) ' SATEM - thicknesses and pwc '
              WRITE(NULOUT,*) ' WRONG SAT ID IN SUOBAREA (3): ',CLSATNB
     &                        ,((CIDSAT(J1,J2),J1=1,2),J2=1,2)
     &                        ,CIDSATS(1),CIDSATS(2),CIDSATS(3)
              CALL FLUSH(NULOUT)
              CALL ABOR1('SUOBAREA: WRONG SAT ID (3)')
            ENDIF
            IAREA=(ISAT-1)*2+1
            IF(LLAND .AND. ISAT.LE.4) IAREA=IAREA+1
!
          ELSE
!
            IAREA=IAREAAUX
!
          ENDIF
!*   I20DEG=20 degrees. Defines N.HEM/TROPICS/S.HEM
        ELSE
          ZLATOB=ROBSAR(ICURPO+NCMLAT)
          ILATOB=NINT(ZLATOB*RDEGREES*100.)
          IF(ILATOB.GE.I20DEG) THEN
            IAREA=1
          ELSEIF(ILATOB.GT.-I20DEG) THEN
            IAREA=2
          ELSE
            IAREA=3
          ENDIF
        ENDIF
!*          2.4   Put AREA in CMA
        II4    = IBITS(ICMOCH, NRETTBP, NRETTOC)
        IIC    = IBITS(ICMOCH, NINSTBP, NINSTOC)
        ICMOCH = 0
        ICMOCH = INSERT(ICMOCH ,IAREA   ,NARETBP)
        ICMOCH = INSERT(ICMOCH ,II4     ,NRETTBP)
        ICMOCH = INSERT(ICMOCH ,IIC     ,NINSTBP)
        ICMOCH = INSERT(ICMOCH ,ICDTYPE ,NCDTBP )
        ROBSAR(ICURPO+NCMOCH) = REAINT(ICMOCH)
!*          2.5   NEXT REPORT
        ENDIF
      ENDDO OBS_LOOP
!     -------------------------------------------------------------
!*       3. CHECK FOR SUCCESSFULNESS
!           ------------------------
      IF(IAREAD.NE.0) THEN
        WRITE(NULOUT,'('' AREA HAS ALREADY BEEN DEFINED'')')
        IF(IAREAD.NE.IOBTOT) THEN
          WRITE(NULOUT,'('' BUT IT WAS DEFINED FOR: '',I10,
     &     '' REPORTS, OUT OF: '',I10)')
     &     IAREAD,IOBTOT
        ENDIF
      ENDIF
!     -------------------------------------------------------------
      RETURN
      END SUBROUTINE SUOBAREA
