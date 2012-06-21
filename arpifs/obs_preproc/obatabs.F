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

!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : LRPOLE   ,LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN
      USE YOMCMA   , ONLY : NMXOTP
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMECTAB , ONLY : MPROMOBS ,NOOPOT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMOTP   ,NCMOCH   ,NCMLAT   ,
     &            NCMLON   ,NCMTLA   ,NCMTLO   ,NCDTBP   ,NCDTOC
      USE YOMLUN   , ONLY : NULERR
      USE YOMCST   , ONLY : RPI
      USE YOMCOCTP , ONLY : NSATEM   ,NSTMCD   ,NSTOVS   ,NGTHR1   ,
     &            NGTHR2   ,NSSMI    ,NSCATT
      USE YOMLEG   , ONLY : RLATI
      USE YOMGEM   , ONLY : NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR

      IMPLICIT LOGICAL(L)


      REAL ZGL1(NDGSA:NDGEN),ZGL2(NDGSA:NDGEN)
#include "fcobs.h"

!        1.       CREATE REQUIRED TABLES
!                 ----------------------

!*          1.0   PRESET

      INOOBS    =   0
      INOTOVS   =   KOFFTOV
      INONTOVS  =   KOFFNTV
      ISCATT    =   KOFFSCA
      ICURPNT   =   KADDR
      Z2PI      = 2.*RPI

      DO JT0  =   1   ,  NMXOTP
        NOOPOT(JT0        )  =  0
      ENDDO

      DO JOBS=1,KOBTOT 
        IOBS = KOFFTOT+JOBS
        MAPOMM(IOBS)          =  0
        MOBPNT(IOBS)          =  0
      ENDDO

!*          1.1   TABLES: *MOBPNT*

      DO JOBS=1,KOBTOT
        IOBS = KOFFTOT+JOBS


!*          1.1.2 INCREASE OBS. COUNTER

        INOOBS           =   INOOBS + 1

!*          1.1.3 CHECK THE CHANGE OF THE ROW??

        IF (NSTTYP .EQ. 1) THEN
          ROBSAR(ICURPNT+NCMTLA) = ROBSAR(ICURPNT+NCMLAT)
          IF (ROBSAR(ICURPNT+NCMLON) .LT. 0.) THEN
            ROBSAR(ICURPNT+NCMTLO) = Z2PI + ROBSAR(ICURPNT+NCMLON)
          ELSE
            ROBSAR(ICURPNT+NCMTLO) = ROBSAR(ICURPNT+NCMLON)
          ENDIF
        ELSEIF (NSTTYP .EQ. 2) THEN

          IAD         = ICURPNT
          ZSLAR = SIN(ROBSAR(IAD+NCMLAT))
          ZSLOR = SIN(ROBSAR(IAD+NCMLON))
          ZCLOR = COS(ROBSAR(IAD+NCMLON))

          ZSLAP  = RMUCEN
          ZCLAP  = SQRT(1. - RMUCEN**2)
          ZSLOP  = SIN(RLOCEN)
          ZCLOP  = COS(RLOCEN)
          ZFACDI = RSTRET
          ITYP   = 2
          CALL TRARECA(ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,1,
     &                 ZSLAP,ZCLAP,ZSLOP,ZCLOP,ZFACDI,ITYP)

          ROBSAR(IAD+NCMTLA) = ASIN(ZSLAC)

          IF ( ZSLOC.LT.0 ) THEN
            ROBSAR(IAD+NCMTLO) = Z2PI - ACOS(ZCLOC)
          ELSE
            ROBSAR(IAD+NCMTLO) = ACOS(ZCLOC)
          ENDIF

        ENDIF

!*          1.1.4 STORE THE POINTER OF THE CURRENT OBS.

        MOBPNT  (IOBS) = ICURPNT

!*          1.1.5 FIND OUT OBS. TYPE

        IOTP             =   INTREA(ROBSAR  (ICURPNT+NCMOTP))
        NOOPOT  (IOTP  ) =   NOOPOT  (IOTP          ) + 1

!*          1.1.6 MAPPING OF OBS. ARRAY TO MODEL ARRAYS

        IF(IOTP.EQ.NSATEM)       THEN
          ICMOCH = INTREA(ROBSAR(ICURPNT+NCMOCH))
          ICDTYP = IBITS(ICMOCH, NCDTBP, NCDTOC)
          IF(ICDTYP.EQ.NGTHR1 .OR. ICDTYP.EQ.NGTHR2 .OR.
     &       ICDTYP.EQ.NSTMCD .OR.
     &       ICDTYP.EQ.NSTOVS .OR.
     &       ICDTYP.EQ.NSSMI       ) THEN
            INOTOVS       =   INOTOVS + 1
            MAPOMM(IOBS)  =   INOTOVS
          ENDIF
        ELSEIF(IOTP.EQ.NSCATT)  THEN
          ISCATT        =   ISCATT + 1
          MAPOMM(IOBS)  =   ISCATT
        ELSE
          INONTOVS      =   INONTOVS + 1
          MAPOMM(IOBS)  =   INONTOVS
        ENDIF

!*          1.2   REDIFINE THE POINTER AND GO FOR THE NEXT OBS.

        ICURPNT = ICURPNT + INTREA(ROBSAR  (ICURPNT+NCMRLN))
      ENDDO

!*          1.3   COUNT NUMBER OF OBS. IN LATITUDE BANDS

      IF (.NOT.LMESSP) THEN
        DO JJPCT = NDGSA,NSLBR
          MPROMOBS(JJPCT) = 0
        ENDDO

        DO JJPCT = NDGSA,NSLBR
          IF (NSLBCT(3,JJPCT) .EQ. 1) THEN
            IF (LRPOLE) THEN
              IGL1 = MAX(0,NSLBCT(1,JJPCT))
              IGL2 = MIN(NDGL+1,NSLBCT(2,JJPCT))
            ELSE
              IGL1 = MAX(1,NSLBCT(1,JJPCT))
              IGL2 = MIN(NDGL,NSLBCT(2,JJPCT))
            ENDIF
            ISTART = IGL1-1
            IF (IGL2 .EQ. NDGL) THEN
              IEND = NDGL+1
            ELSE
              IEND = IGL2
            ENDIF
            ZGL1(JJPCT)=RLATI(ISTART)
            ZGL2(JJPCT)=RLATI(IEND)
          ELSE
            ZGL1(JJPCT)=-1000.
            ZGL2(JJPCT)=-1000.
          ENDIF
        ENDDO      

        DO JOBS=1,KOBTOT
          IOBS = KOFFTOT+JOBS
          ICURPO = MOBPNT(IOBS)
          ZLAT = ROBSAR(ICURPO+NCMTLA)
          DO JJPCT = NDGSA,NSLBR
            IF(ZLAT.LE.ZGL1(JJPCT).AND.ZLAT.GT.ZGL2(JJPCT)) THEN
              MPROMOBS(JJPCT) = MPROMOBS(JJPCT)+1
            ENDIF
          ENDDO    
        ENDDO

        IOBTOT=0
        DO JJPCT = NDGSA,NSLBR
          IOBTOT = IOBTOT + MPROMOBS(JJPCT)
        ENDDO
        IF(IOBTOT.NE.KOBTOT) THEN
          WRITE(NULERR,'(A,2I8)')
     &     ' OBATABS : SUM OF  MPROMOBS .NE. KOBTOT ',IOBTOT,KOBTOT
          CALL ABOR1('OBATABS: ABOR1 CALLED')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!        2.       TERMINATE SCAN
!                 --------------


!*          2.1   CHECK ACTUAL NOS OF OBSERVATIONS

      INOTOVS   = INOTOVS  -  KOFFTOV
      INONTOVS  = INONTOVS -  KOFFNTV
      ISCATT    = ISCATT   -  KOFFSCA

      ICHECK = 1
      IF(KOBTOT.NE.INOOBS)      THEN
        WRITE(NULERR,'('' ** TOTAL NO. OF OBSERVATIONS INCONSISTENT'')'
     &   )
        WRITE(NULERR,'('' ** KOBTOT (COMING FROM THE SETUP-PREOB):'',
     &   I10)') KOBTOT
        WRITE(NULERR,'('' ** INOOBS (FOUND IN SUOBA)             :'',
     &   I10)') INOOBS
        ICHECK = 0
      ENDIF
      IF(KOBTOV.NE.INOTOVS)     THEN
        WRITE(NULERR,'('' ** NO. OF TOVS OBS. INCONSISTENT'')'
     &   )
        WRITE(NULERR,'('' ** KOBTOV (COMING FROM THE SETUP-PREOB):'',
     &   I10)') KOBTOV
        WRITE(NULERR,'('' ** INOTOVS (FOUND IN SUOBA)            :'',
     &   I10)') INOTOVS
        ICHECK = 0
      ENDIF
      IF(KOBNTV.NE.INONTOVS)     THEN
        WRITE(NULERR,'('' ** NO. OF NON-TOVS OBS. INCONSISTENT'')'
     &   )
        WRITE(NULERR,'('' ** KOBNTV (COMING FROM THE SETUP-PREOB):'',
     &   I10)') KOBNTV
        WRITE(NULERR,'('' ** INONTOVS (FOUND IN SUOBA)           :'',
     &   I10)') INONTOVS
        ICHECK = 0
      ENDIF
      IF(KOBSCA.NE.ISCATT)     THEN
        WRITE(NULERR,'('' ** NO. OF SCATT. OBS. INCONSISTENT'')'
     &   )
        WRITE(NULERR,'('' ** KOBSCA (COMING FROM THE SETUP-PREOB):'',
     &   I10)') KOBSCA
        WRITE(NULERR,'('' ** ISCATT (FOUND IN SUOBA)           :'',
     &   I10)') ISCATT
        ICHECK = 0
      ENDIF
      IF (ICHECK .NE. 1 ) THEN
        CALL ABOR1(' OBATABS: INCONSISTENCIES')
      ENDIF
!*
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE OBATABS
