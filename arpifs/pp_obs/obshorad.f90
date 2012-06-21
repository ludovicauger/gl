      SUBROUTINE OBSHORAD(
     & KGL1,KGL2,KIBUFP1,KSTOSQN,KENOSQN,KASLB1,KPROMB,KPROMBMP,
     & KOBB1,POBB1)

!     *OBSHORAD* - Horizontal interpolation of the model variables
!                  from grid points to observation points (adjoint part)

!     Purpose.
!     -------
!        To prepare use of semi-lagrangian interpolation routines.

!     Interface.
!     ---------
!        CALL OBSHORAD(...)

!     Explicit arguments :
!     --------------------
!            KGL1     = START LAT.
!            KGL2     = END LAT.
!            KIBUFP1  = S/L BUFFERS TABLE
!            POBB1    = S/L BUFFER

!     Externals
!     ---------
!        SLINTAD - S/L INTERPOLATOR

!     Author
!     ------
!        Drasko Vasiljevic *ECMWF*

!     Modifications
!     -------------
!     90-05-19 Original by D. Vasiljevic
!     92-12-01 JN.Thepaut  : change of name conventions.
!     92-11-03 F.Bouttier  : Process just one obs for the E.K.F.
!     94-09-18 M.Hamrud    : Multi-tasking change
!     95-09-20 H.Jarvinen  : New CMA- file format
!     95-12-07 F.Bouttier  : Add LDMVO5 option, clean Canari
!     96-12-01 M.Hamrud    : Message passing including 4D-var
!     97-05-27 F.Taillefer : Add DL and DM for the wind orientation
!     97-11-17 E.Andersson : Introduce CIW and O3
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NFLEVG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI
      USE YOMCT0   , ONLY : LELAM    ,LRPLANE  ,LMESSP
      USE YOMGEM   , ONLY : NSTTYP
      USE YOMLEG   , ONLY : RLATI
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMOTP   ,NCMOCH   ,NCMTLA   ,NCMTLO   ,
     &            NCDTBP   ,NCDTOC
      USE YOMANCS  , ONLY : RMDI
      USE YOMSC2   , ONLY : NOBB1    ,NFLDOBB1
      USE YOMECTAB , ONLY : NTSLTOBOFF,NTSLOTNO
      USE YOMMP    , ONLY : MYPROC
      USE YOMGLOBS , ONLY : NSTAGLOBS,NTYPEOBS ,NSTARECVAD,RLATRECVAD,
     &            RLONRECVAD,NGLOBKEYAD

      IMPLICIT LOGICAL(L)


      REAL POBB1 (KASLB1,NFLDOBB1,KOBB1)

      INTEGER,INTENT(IN) :: KIBUFP1(NDGSA:NDGEN)
      INTEGER,INTENT(IN) :: KGL1,KGL2
      REAL,TARGET  :: ZSL(KPROMB,8*NFLEVG+6)
      REAL,POINTER :: ZSLU    (:,:)
      REAL,POINTER :: ZSLV    (:,:)
      REAL,POINTER :: ZSLT    (:,:)
      REAL,POINTER :: ZSLQ    (:,:)
      REAL,POINTER :: ZSLO3   (:,:)
      REAL,POINTER :: ZSLSP   (:)
      REAL,POINTER :: ZSLTS   (:)
      REAL,POINTER :: ZSLWS   (:)
      REAL,POINTER :: ZSLSN   (:)
      REAL,POINTER :: ZSLZ0   (:)
      REAL,POINTER :: ZSLWL   (:)
      REAL,POINTER :: ZSLCLW  (:,:)
      REAL,POINTER :: ZSLCIW  (:,:)
      REAL,POINTER :: ZSLCC   (:,:)
      REAL ZSLDL   (KPROMB)
      REAL ZSLDM   (KPROMB)
      REAL ZSLUMP  (KPROMBMP,NFLEVG)
      REAL ZSLVMP  (KPROMBMP,NFLEVG)
      REAL ZSLTMP  (KPROMBMP,NFLEVG)
      REAL ZSLQMP  (KPROMBMP,NFLEVG)
      REAL ZSLO3MP (KPROMBMP,NFLEVG)
      REAL ZSLCLWMP(KPROMBMP,NFLEVG)
      REAL ZSLCIWMP(KPROMBMP,NFLEVG)
      REAL ZSLCCMP (KPROMBMP,NFLEVG)
      REAL ZSLSPMP (KPROMBMP)
      REAL ZSLTSMP (KPROMBMP)
      REAL ZSLWSMP (KPROMBMP)
      REAL ZSLSNMP (KPROMBMP)
      REAL ZSLZ0MP (KPROMBMP)
      REAL ZSLWLMP (KPROMBMP)
      REAL ZSLDLMP (KPROMBMP)
      REAL ZSLDMMP (KPROMBMP)
      REAL ZLON(KPROMB,NFLEVG),ZLAT(KPROMB,NFLEVG)
      REAL Z1(KPROMB),Z2(KPROMB)
      INTEGER IOBTYP(KPROMBMP),ICDTYP(KPROMBMP)
      INTEGER IOBNUM(KPROMBMP)

#include "fcobs.h"
!    --------------------------------------------------------------------
!*       1. PRESET
!           ------

      CALL GSTATS(44,0)

      ITS = NTSLOTNO

      IPT = 0
      ZSLU => ZSL(:,IPT+1:IPT+NFLEVG)
      IPT = IPT+NFLEVG
      ZSLV => ZSL(:,IPT+1:IPT+NFLEVG)
      IPT = IPT+NFLEVG
      ZSLT => ZSL(:,IPT+1:IPT+NFLEVG)
      IPT = IPT+NFLEVG
      ZSLQ => ZSL(:,IPT+1:IPT+NFLEVG)
      IPT = IPT+NFLEVG
      ZSLSP => ZSL(:,IPT+1)
      IPT = IPT+1
      ZSLO3=> ZSL(:,IPT+1:IPT+NFLEVG)
      IPT = IPT+NFLEVG
      ZSLTS => ZSL(:,IPT+1)
      IPT = IPT+1
      ZSLWS => ZSL(:,IPT+1)
      IPT = IPT+1
      ZSLSN => ZSL(:,IPT+1)
      IPT = IPT+1
      ZSLZ0 => ZSL(:,IPT+1)
      IPT = IPT+1
      ZSLWL => ZSL(:,IPT+1)
      IPT = IPT+1
      ZSLCLW => ZSL(:,IPT+1:IPT+NFLEVG)
      IPT = IPT+NFLEVG
      ZSLCIW => ZSL(:,IPT+1:IPT+NFLEVG)
      IPT = IPT+NFLEVG
      ZSLCC => ZSL(:,IPT+1:IPT+NFLEVG)
      IPT = IPT+NFLEVG


!*       1.1   EXTRACT LAT., LON., OBS. TYPE AND OBS. NUMBERS

      IOBS = 0
      IF(LMESSP) THEN
        IOFFTS = NSTARECVAD(1,ITS)
        DO JOBS=1,KPROMB
          IOBS = NGLOBKEYAD(IOFFTS+JOBS)
          ZLAT(IOBS,1) = RLATRECVAD(IOFFTS+JOBS)
          ZLON(IOBS,1) = RLONRECVAD(IOFFTS+JOBS)
        ENDDO
        DO JOBS=1,KPROMB
          IF (ZLON(JOBS,1).LT.0.) THEN
            ZLON(JOBS,1) = ZLON(JOBS,1) + 2.*RPI
          ENDIF
          IF (ZLON(JOBS,1).GE.2.*RPI) THEN
            ZLON(JOBS,1) = ZLON(JOBS,1) - 2.*RPI
          ENDIF
        ENDDO
        DO JLEV=2,NFLEVG
          DO JOBS=1,KPROMB
            ZLAT(JOBS,JLEV) = ZLAT(JOBS,1)
            ZLON(JOBS,JLEV) = ZLON(JOBS,1)
          ENDDO
        ENDDO
        IOFF = NSTAGLOBS(MYPROC,ITS)
        IOFFTOT = NTSLTOBOFF(ITS)
        DO JOBS=1,KPROMBMP
          IOBS = IOFFTOT + JOBS
          IOBTYP(JOBS) = NTYPEOBS(IOFF+JOBS)
          IOBNUM(JOBS) = MAPOMM(IOBS)
        ENDDO
      ELSE
        DO JOBS = KSTOSQN , KENOSQN
          ICURPO = MOBPNT(JOBS)
          ZZ = ROBSAR(ICURPO+NCMTLA)
          IF ( LELAM ) THEN
            IF (ZZ.EQ.RMDI .OR. ZZ.LT.KGL1 .OR. ZZ.GT.KGL2) CYCLE
          ELSE
            IF (ZZ.GT.RLATI(KGL1) .OR. ZZ.LT.RLATI(KGL2)) CYCLE
          ENDIF
          IOBS = IOBS+1
          DO JLEV = 1 , NFLEVG
            IF ( LRPLANE ) THEN
              ZLAT(IOBS,JLEV) = ROBSAR(ICURPO+NCMTLA) + 1.
              ZLON(IOBS,JLEV) = ROBSAR(ICURPO+NCMTLO) + 1.
            ELSE
              ZLAT(IOBS,JLEV) = ROBSAR(ICURPO+NCMTLA)
              ZLON(IOBS,JLEV) = ROBSAR(ICURPO+NCMTLO)
            ENDIF
            IF (ZLON(IOBS,JLEV).LT.0.) THEN
              ZLON(IOBS,JLEV) = ZLON(IOBS,JLEV) + 2.*RPI
            ENDIF
            IF (ZLON(IOBS,JLEV).GE.2.*RPI) THEN
              ZLON(IOBS,JLEV) = ZLON(IOBS,JLEV) - 2.*RPI
            ENDIF
          ENDDO  
          IOBTYP (IOBS) = INTREA(ROBSAR(ICURPO+NCMOTP))
          ICMOCH        = INTREA(ROBSAR(ICURPO+NCMOCH))
          ICDTYP (IOBS) = IBITS(ICMOCH, NCDTBP , NCDTOC)
          IOBNUM(IOBS)  = MAPOMM(JOBS)
        ENDDO
        IF (IOBS.NE.KPROMB) THEN
          WRITE(UNIT=NULOUT,FMT='('' IOBS AND KPROMB DO NOT AGREE'')')
          WRITE(UNIT=NULOUT,FMT='('' IOBS  ='',I10)') IOBS
          WRITE(UNIT=NULOUT,FMT='('' KPROMB='',I10)') KPROMB
          CALL ABOR1('OBSHORAD')
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
!*       2. TAKE INTERPOLATED VARIABLES FROM GOMU ETC.
!           ------------------------------------------

      CALL INSOBSEQAD(KPROMBMP,IOBNUM,IOBTYP,
     &                ZSLUMP  ,ZSLVMP  ,ZSLTMP  ,ZSLQMP  ,ZSLO3MP,
     &                ZSLCLWMP,ZSLCIWMP,ZSLCCMP ,
     &                ZSLSPMP ,
     &                ZSLDLMP ,ZSLDMMP ,
     &                ZSLTSMP ,ZSLWSMP ,ZSLSNMP ,ZSLZ0MP ,ZSLWLMP)

!*      2.2  EXCHANGE OBS.EQ.

      IF (LMESSP) THEN
        CALL GSTATS(44,2)
        CALL GSTATS(94,0)
        CALL MPOBSEQAD(KPROMB  ,KPROMBMP,
     &                 ZSLU    ,ZSLV    ,ZSLT    ,ZSLQ    ,ZSLO3  ,
     &                 ZSLCLW  ,ZSLCIW  ,ZSLCC   ,
     &                 ZSLSP   ,
     &                 ZSLDL   ,ZSLDM   ,
     &                 ZSLTS   ,ZSLWS   ,ZSLSN   ,ZSLZ0   ,ZSLWL  ,
     &                 ZSLUMP  ,ZSLVMP  ,ZSLTMP  ,ZSLQMP  ,ZSLO3MP,
     &                 ZSLCLWMP,ZSLCIWMP,ZSLCCMP ,
     &                 ZSLSPMP ,
     &                 ZSLDLMP ,ZSLDMMP ,
     &                 ZSLTSMP ,ZSLWSMP ,ZSLSNMP ,ZSLZ0MP ,ZSLWLMP)

        CALL GSTATS(94,1)
        CALL GSTATS(44,3)
      ELSE
        ZSLU(:,:)  = ZSLUMP(:,:)
        ZSLV(:,:)  = ZSLVMP(:,:)
        ZSLT(:,:)  = ZSLTMP(:,:)
        ZSLQ(:,:)  = ZSLQMP(:,:)
        ZSLO3(:,:) = ZSLO3MP(:,:)
        ZSLCLW(:,:)= ZSLCLWMP(:,:)
        ZSLCIW(:,:)= ZSLCIWMP(:,:)
        ZSLCC(:,:) = ZSLCCMP(:,:)
        ZSLSP(:)   = ZSLSPMP(:)
        ZSLTS(:)   = ZSLTSMP(:)
        ZSLWS(:)   = ZSLWSMP(:)
        ZSLSN(:)   = ZSLSNMP(:)
        ZSLZ0(:)   = ZSLZ0MP(:)
        ZSLWL(:)   = ZSLWLMP(:)
        ZSLDL(:)   = ZSLDLMP(:)
        ZSLDM(:)   = ZSLDMMP(:)
      ENDIF

!    -------------------------------------------------------------------
!*       3.  S/L INTERPOLATOR
!            ----------------

!*      3.1   Convert u and v from geographical to model grid

      IF (NSTTYP.EQ.2) THEN
        DO JLEV = 1 , NFLEVG
          DO JOBS = 1 , IOBS
            Z1(JOBS) = ZSLU(JOBS,JLEV)*ZSLDM(JOBS) +
     &       ZSLV(JOBS,JLEV)*ZSLDL(JOBS)
            Z2(JOBS) = ZSLV(JOBS,JLEV)*ZSLDM(JOBS) -
     &       ZSLU(JOBS,JLEV)*ZSLDL(JOBS)
          ENDDO
          DO JOBS = 1 , IOBS
            ZSLU(JOBS,JLEV) = Z1(JOBS)
            ZSLV(JOBS,JLEV) = Z2(JOBS)
          ENDDO
        ENDDO
      ENDIF

!*      3.2   Interpolation

      CALL SLINTAD(
     & KSTOSQN,KENOSQN,KPROMB,KGL1,KGL2,KIBUFP1,KASLB1,
     & ZLAT    ,ZLON    ,POBB1   ,ZSL)

      CALL GSTATS(44,1)

!    -------------------------------------------------------------------

      RETURN
      END SUBROUTINE OBSHORAD
