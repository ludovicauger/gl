      SUBROUTINE OBATABS(KADDR,KOBTOT ,KOBTOV ,KOBNTV ,KOBSCA,
     &                         KOFFTOT,KOFFTOV,KOFFNTV,KOFFSCA)

!**** SUBROUTINE OBATABS - CREATE NEEDED OBS. TABLES


!          D. VASILJEVIC     ECMWF          20/5/1991

!*    METHOD
!     ------
!        THE OBS. (CMA) ARRAY FILE IS SEARCHED AND TABLES CREATED.1RAY

!*    EXTERNALS
!     ---------
!        CALL OBATABS(KADDR)
!     WHERE KADDR = AN ADDRESS (STARTING) OF OBS. (CMA) ARRAY

!        OBATABS IS CALLED BY SUBROUTINE SUOBS AND OBSM.

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        Heikki Jarvinen 95-09-20 : New CMA- file format
!        Mats hamrud     95-09-20 : New CMA- file format
!        Erik Andersson  97-01-08 : Prepare for RTOVS
!        R. Randriamampianina 97-04-17 : ALADIN 3DVAR
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LRPOLE in YOMCT0 and of code under LRPOLE.
!        J.N. Thepaut    98-08-26 : initialise NCMESQN

!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LMESSP   ,LELAM
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDGUN    ,
     &            NDGUX    ,NDLUN    ,NDLUX
      USE YOMDIMO  , ONLY : NMXOBS
      USE YOMCMA   , ONLY : NMXOTP
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMECTAB , ONLY : MPROMOBS ,NOOPOT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMOTP   ,NCMOCH   ,NCMLAT   ,
     &            NCMLON   ,NCMTLA   ,NCMTLO   ,NCDTBP   ,NCDTOC   ,
     &            NCMBLN   ,NCMHLN   ,NCMNLV   ,NCMREV1
      USE YOMCMBDY , ONLY : NCMDEV1  ,NCMDSTA  ,NCMESQN  ,NCMFLG
      USE YOMLUN   , ONLY : NULERR   ,NULOUT
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMCOCTP , ONLY : NSATEM   ,NSTMCD   ,NSTOVS   ,NGTHR1   ,
     &            NGTHR2   ,NSSMI    ,NSCATT
      USE YOMLEG   , ONLY : RLATI
      USE YOMGEM   , ONLY : NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR
      USE YEMGEO   , ONLY : ELON1    ,ELAT1    ,ELON2    ,ELAT2    ,
     &            EDELX    ,EDELY
      USE YOMANCS  , ONLY : RMDI

      IMPLICIT LOGICAL(L)

      REAL ZGL1(NDGSA:NDGEN),ZGL2(NDGSA:NDGEN)
      REAL ZSLAR(NMXOBS), ZSLOR(NMXOBS), ZCLOR(NMXOBS)
      REAL ZSLAC(NMXOBS), ZSLOC(NMXOBS), ZCLOC(NMXOBS)
      REAL PGX(NMXOBS), PGY(NMXOBS)
      INTEGER IOBNUMA(NMXOBS)

#include "fcobs.h"

!     ------------------------------------------------------------------
!*       1.       CREATE REQUIRED TABLES
!                 ----------------------

!*          1.0   PRESET

      INOOBS   = 0
      INOTOVS  = KOFFTOV
      INONTOVS = KOFFNTV
      ISCATT   = KOFFSCA
      ICURPNT  = KADDR
      Z2PI     = 2.*RPI

      DO JT0 = 1 , NMXOTP
        NOOPOT(JT0) = 0
      ENDDO

      DO JOBS = 1 , KOBTOT 
        IOBS = KOFFTOT+JOBS
        MAPOMM(IOBS) = 0
        MOBPNT(IOBS) = 0
      ENDDO

!*          1.1   TABLES: *MOBPNT*

      DO JOBS = 1 , KOBTOT
        IOBS = KOFFTOT+JOBS

!*          1.1.2 INCREASE OBS. COUNTER

        INOOBS = INOOBS + 1

!*          1.1.3 STORE THE POINTER OF THE CURRENT OBS.

        MOBPNT(IOBS) = ICURPNT

!*          1.1.4 FIND OUT OBS. TYPE

        IOTP = INTREA(ROBSAR(ICURPNT+NCMOTP))
        NOOPOT(IOTP) = NOOPOT(IOTP) + 1

!*          1.1.5 MAPPING OF OBS. ARRAY TO MODEL ARRAYS

        IF (IOTP.EQ.NSATEM) THEN
          ICMOCH = INTREA(ROBSAR(ICURPNT+NCMOCH))
          ICDTYP = IBITS(ICMOCH, NCDTBP, NCDTOC)
          IF(ICDTYP.EQ.NGTHR1 .OR. ICDTYP.EQ.NGTHR2 .OR.
     &       ICDTYP.EQ.NSTMCD .OR.
     &       ICDTYP.EQ.NSTOVS .OR.
     &       ICDTYP.EQ.NSSMI       ) THEN
            INOTOVS = INOTOVS + 1
            MAPOMM(IOBS) = INOTOVS
          ENDIF
        ELSEIF(IOTP.EQ.NSCATT) THEN
          ISCATT = ISCATT + 1
          MAPOMM(IOBS) = ISCATT
        ELSE
          INONTOVS = INONTOVS + 1
          MAPOMM(IOBS) = INONTOVS
        ENDIF

!*          1.1.6 INITALIZE NCMESQN

        IOTP   = INTREA(ROBSAR(ICURPNT+NCMOTP))
        ICMHLN = INTREA(ROBSAR(ICURPNT+NCMHLN))
        ICMBLN = INTREA(ROBSAR(ICURPNT+NCMBLN))
        INBWAG = INTREA(ROBSAR(ICURPNT+NCMNLV))
        DO JW = 1,INBWAG
           IADW = ICURPNT + ICMHLN +(JW-1)*ICMBLN
           ROBSAR(IADW+NCMESQN)=REAINT(JW)
        ENDDO

!*          1.2   REDEFINE THE POINTER AND GO FOR THE NEXT OBS.

        ICURPNT = ICURPNT + INTREA(ROBSAR(ICURPNT+NCMRLN))
      ENDDO

!*          1.3   CHECK THE CHANGE OF THE ROW??

      IF ( .NOT.LELAM ) THEN

        IF (NSTTYP .EQ. 1) THEN
          DO JOBS = 1 , KOBTOT
            IAD = MOBPNT(KOFFTOT+JOBS)
            ROBSAR(IAD+NCMTLA) = ROBSAR(IAD+NCMLAT)
            IF (ROBSAR(IAD+NCMLON).LT.0.) THEN
              ROBSAR(IAD+NCMTLO) = Z2PI + ROBSAR(IAD+NCMLON)
            ELSE
              ROBSAR(IAD+NCMTLO) = ROBSAR(IAD+NCMLON)
            ENDIF
          ENDDO
        ELSEIF (NSTTYP.EQ.2) THEN
          DO JOBS = 1 , KOBTOT
            IAD = MOBPNT(KOFFTOT+JOBS)
            ZSLAR(JOBS) = SIN(ROBSAR(IAD+NCMLAT))
            ZSLOR(JOBS) = SIN(ROBSAR(IAD+NCMLON))
            ZCLOR(JOBS) = COS(ROBSAR(IAD+NCMLON))
          ENDDO
          ZSLAP  = RMUCEN
          ZCLAP  = SQRT(1. - RMUCEN**2)
          ZSLOP  = SIN(RLOCEN)
          ZCLOP  = COS(RLOCEN)
          ZFACDI = RSTRET
          ITYP   = 2
          CALL TRARECA(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,KOBTOT,
     &                 ZSLAP,ZCLAP,ZSLOP,ZCLOP,ZFACDI,ITYP)
          DO JOBS = 1 , KOBTOT
            IAD = MOBPNT(KOFFTOT+JOBS)
            ROBSAR(IAD+NCMTLA) = ASIN(ZSLAC(JOBS))
            IF ( ZSLOC(JOBS).LT.0 ) THEN
              ROBSAR(IAD+NCMTLO) = Z2PI - ACOS(ZCLOC(JOBS))
            ELSE
              ROBSAR(IAD+NCMTLO) = ACOS(ZCLOC(JOBS))
            ENDIF
          ENDDO
        ENDIF

      ELSE
!         For the limited area model ALADIN


        ZEXT = (15.*RPI)/180.
        ZELAT1 = ELAT1 - ZEXT
        ZELAT2 = ELAT2 + ZEXT
        ZELON1 = ELON1 - ZEXT
        ZELON2 = ELON2 + ZEXT

!  calculation of the limites of the domain C+I in the working grid 
        ZX1 = REAL(NDLUN-1)
        ZX2 = REAL(NDLUX-1)
        ZY1 = REAL(NDGUN-1)
        ZY2 = REAL(NDGUX-1)

!  initialisation (X,Y) coordinates to the missing value (RMDI)
        DO JOBS = 1 , KOBTOT
          IAD = MOBPNT(KOFFTOT+JOBS)
          ROBSAR(IAD+NCMTLA) = RMDI
          ROBSAR(IAD+NCMTLO) = RMDI
        ENDDO

!  transformation from the sphere to the working grid 
        IOBS = 0
        DO JOBS = 1 , KOBTOT 
          IAD  = MOBPNT(KOFFTOT+JOBS)
          ZLAT = ROBSAR(IAD+NCMLAT)
          ZLON = ROBSAR(IAD+NCMLON)
          IF (ZLON.LT.0.) ZLON = ZLON + Z2PI
          IF (ELON1.LT.0. .OR. ELON1.GT.Z2PI) CALL ABOR1('ELON1')
          IF (ELON2.LT.0. .OR. ELON2.GT.Z2PI) CALL ABOR1('ELON2')
          IF (ZLON.LT.0. .OR. ZLON.GT.Z2PI) CALL ABOR1('ZLON')
          ZTLON = (ZLON-ZELON1)*(ZLON-ZELON2)*(ELON2-ELON1)
          IF (ZLAT.GE.ZELAT1.AND.ZLAT.LE.ZELAT2.AND.ZTLON.LE.0.) THEN
            IOBS          = IOBS+1
            IOBNUMA(IOBS) = JOBS
            PGY(IOBS)     = ZLAT
            PGX(IOBS)     = ZLON
          ENDIF
        ENDDO
        ILEN = IOBS

        CALL EGGDIR(RPI,RA,EDELX,EDELY,ILEN,1,ILEN,NULOUT,PGX,PGY)

!  Initial. of the (X,Y) coord. for the obs. inside the C+I domain
        DO JOBS = 1 , ILEN
          IAD = MOBPNT(IOBNUMA(JOBS))
          ZY  = PGY(JOBS) / EDELY
          ZX  = PGX(JOBS) / EDELX
          IF ( ZX.GE.ZX1 .AND. ZX.LE.ZX2 .AND.
     &         ZY.GE.ZY1 .AND. ZY.LE.ZY2      ) THEN
            ROBSAR(IAD+NCMTLA) = ZY
            ROBSAR(IAD+NCMTLO) = ZX
          ENDIF
        ENDDO
      ENDIF

!*          1.4   COUNT NUMBER OF OBS. IN LATITUDE BANDS

      IF (.NOT.LMESSP) THEN
        DO JJPCT = NDGSA,NSLBR
          MPROMOBS(JJPCT) = 0
        ENDDO

!ocl scalar
        DO JJPCT = NDGSA,NSLBR
          IF (NSLBCT(3,JJPCT) .EQ. 1) THEN
            IGL1 = MAX(1,NSLBCT(1,JJPCT))
            IGL2 = MIN(NDGL,NSLBCT(2,JJPCT))
            ISTART = IGL1-1
            IF (IGL2 .EQ. NDGL) THEN
              IEND = NDGL+1
            ELSE
              IEND = IGL2
            ENDIF
            IF (LELAM) THEN
              ZGL1(JJPCT)=REAL(ISTART)
              ZGL2(JJPCT)=REAL(IEND)
            ELSE
              ZGL1(JJPCT)=RLATI(ISTART)
              ZGL2(JJPCT)=RLATI(IEND)
            ENDIF
          ELSE
            ZGL1(JJPCT)=-1000.
            ZGL2(JJPCT)=-1000.
          ENDIF
        ENDDO      

        DO JOBS=1,KOBTOT
          IOBS = KOFFTOT+JOBS
          ICURPO = MOBPNT(IOBS)
          ZLAT = ROBSAR(ICURPO+NCMTLA)
          IF (LELAM) THEN
            DO JJPCT = NDGSA,NSLBR
              IF (ZLAT.NE.RMDI) THEN
                IF(ZLAT.GE.ZGL1(JJPCT).AND.ZLAT.LT.ZGL2(JJPCT)) THEN
                  MPROMOBS(JJPCT) = MPROMOBS(JJPCT)+1
                ENDIF
              ENDIF
            ENDDO
          ELSE
            DO JJPCT = NDGSA,NSLBR
                IF(ZLAT.LE.ZGL1(JJPCT).AND.ZLAT.GT.ZGL2(JJPCT)) THEN
                  MPROMOBS(JJPCT) = MPROMOBS(JJPCT)+1
                ENDIF
            ENDDO        
          ENDIF    
        ENDDO

        IOBTOT=0
        DO JJPCT = NDGSA,NSLBR
          IOBTOT = IOBTOT + MPROMOBS(JJPCT)
        ENDDO
        IF (.NOT.LELAM.AND.(IOBTOT.NE.KOBTOT)) THEN
          WRITE(NULERR,'(A,2I8)')
     &         ' OBATABS : SUM OF  MPROMOBS .NE. KOBTOT ',IOBTOT,KOBTOT
          CALL ABOR1('OBATABS: ABOR1 CALLED')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       2.       TERMINATE SCAN
!                 --------------

!*          2.1   CHECK ACTUAL NOS OF OBSERVATIONS

      INOTOVS  = INOTOVS  - KOFFTOV
      INONTOVS = INONTOVS - KOFFNTV
      ISCATT   = ISCATT   - KOFFSCA

      ICHECK = 1
      IF (KOBTOT.NE.INOOBS) THEN
        WRITE(NULERR,'('' ** TOTAL NO. OF OBSERVATIONS INCONSISTENT'')')
        WRITE(NULERR,'('' ** KOBTOT (COMING FROM THE SETUP-PREOB):'',
     &        I10)') KOBTOT
        WRITE(NULERR,'('' ** INOOBS (FOUND IN SUOBA)             :'',
     &        I10)') INOOBS
        ICHECK = 0
      ENDIF
      IF (KOBTOV.NE.INOTOVS) THEN
        WRITE(NULERR,'('' ** NO. OF TOVS OBS. INCONSISTENT'')')
        WRITE(NULERR,'('' ** KOBTOV (COMING FROM THE SETUP-PREOB):'',
     &        I10)') KOBTOV
        WRITE(NULERR,'('' ** INOTOVS (FOUND IN SUOBA)            :'',
     &        I10)') INOTOVS
        ICHECK = 0
      ENDIF
      IF (KOBNTV.NE.INONTOVS) THEN
        WRITE(NULERR,'('' ** NO. OF NON-TOVS OBS. INCONSISTENT'')')
        WRITE(NULERR,'('' ** KOBNTV (COMING FROM THE SETUP-PREOB):'',
     &        I10)') KOBNTV
        WRITE(NULERR,'('' ** INONTOVS (FOUND IN SUOBA)           :'',
     &        I10)') INONTOVS
        ICHECK = 0
      ENDIF
      IF (KOBSCA.NE.ISCATT) THEN
        WRITE(NULERR,'('' ** NO. OF SCATT. OBS. INCONSISTENT'')')
        WRITE(NULERR,'('' ** KOBSCA (COMING FROM THE SETUP-PREOB):'',
     &        I10)') KOBSCA
        WRITE(NULERR,'('' ** ISCATT (FOUND IN SUOBA)           :'',
     &        I10)') ISCATT
        ICHECK = 0
      ENDIF
      IF (ICHECK.NE.1) THEN
        CALL ABOR1(' OBATABS: INCONSISTENCIES')
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE OBATABS
