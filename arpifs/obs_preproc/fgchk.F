      SUBROUTINE FGCHK(PREPORT,KRLN,KSQN)

!**** SUBROUTINE FGCHK - FIRST GUESS CHECK FOR FOLLOWING VARIABLES:
!                        Z/PS/DZ/T/Q/RH/RH2M

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        FIRST GUESS CHECK FOR Z/T/Q/RH/TD/T2M/TD2M/RH2M/

!**   INTERFACE
!     ---------

!     ***CALL*FGCHK(PREPORT,KRLN,KSQN)
!     WHERE PREPORT = THE WHOLE REPORT IN A REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KSQN    = SEQUENCE NUMBER OF THE DATUM

!        FGCHK IS CALLED BY SUBROUTINE FIRST

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!        SETDFL - SET DATUM FLAG
!        CHDSTA - CHANGE DATUM STATUS
!        CHDEVE - CHANGE (ADD) DATUM EVENT

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!      J.N. Thepaut 26 august 98 : use geographical coordinate for diagnostics.
!     -------------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMOTP   ,NCMOCH   ,
     &            NCMNLV   ,NCMTLA   ,NCMTLO   ,NCDTBP   ,NCDTOC   ,
     &            NCMLAT   ,NCMLON
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMESQN  ,NCMPPP   ,
     &            NCMVAR   ,NCMOMF   ,NCMFOE   ,NCMFGE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCOCTP , ONLY : NAIREP   ,NDRIBU   ,NPAOB
      USE YOMANCS  , ONLY : RMDI     ,RDEGREES
      USE YOMALIM  , ONLY : NFLLIM
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMSCC   , ONLY : LSCDPR
      USE YOMNMEV  , ONLY : ND1EVENT
      USE YOMFGLIM , ONLY : RMULZF   ,RMULPS   ,RMULDZ   ,RMULTF   ,
     &            RMULRH   ,RMULQF

      IMPLICIT LOGICAL(L)

#include "fcobs.h"

      REAL PREPORT(KRLN)
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.1   DATUM POINTER

      IHLN = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      INLV = INTREA(PREPORT(NCMNLV))

!*          1.2   FOR EXTENDED CMA

      IF(KSQN.LE.INLV) THEN
        IPOS = IHLN + (KSQN-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDIF

!*          1.3   FOR COMPRESSED CMA

      DO J = 1, INLV
        IPOS = IHLN + (J-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDDO

!*          1.4   SOMETHING IS WRONG

      CALL ABOR1(' FGCHK : SEQUENCE NUMBER NOT FOUND ')
!*
!     ------------------------------------------------------------------

!        2.       FIND OUT OBSERVATION
!                 --------------------
!*
!           2.1   WHICH VARIABLE

 2    CONTINUE
      ICMVNM = INTREA(PREPORT(IPOS+NCMVNM))
!*
!           2.2   COLLECT REPORT/VARIABLE INFORMATION

!              2.2.1   OBS.AND CODE TYPE, LATITUDE, STATION ID

      IOBTYP = INTREA(PREPORT(NCMOTP))
      ICMOCH = INTREA(PREPORT(NCMOCH))
      ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
      ZOBLAT = PREPORT(NCMLAT)*RDEGREES
      ZOBLON = PREPORT(NCMLON)*RDEGREES
!*
!              2.2.2   OBSERVATION

      Z    = PREPORT(IPOS+NCMVAR)         ! OBSERVED VARIABLE
      ZDEP = PREPORT(IPOS+NCMOMF)         ! FIRST GUESS DEPARTURE
      ZFOE = PREPORT(IPOS+NCMFOE)         ! FINAL OBSERVATION ERROR
      ZFGE = PREPORT(IPOS+NCMFGE)         ! FIRST GUESS ERROR
      ZFG  = Z - ZDEP                     ! FIRST GUESS VALUE
      IVCO = INTREA(PREPORT(IPOS+NCMVCO)) ! VERTICAL COORDINATE TYPE
      ZPPP = PREPORT(IPOS+NCMPPP)         ! VERTICAL COORDINATE
!*
!           2.4   CHECK IF SOMETHING IS MISSING

      IF(ZDEP.EQ.RMDI .OR.
     &   ZFOE.EQ.RMDI .OR.
     &   ZFGE.EQ.RMDI) GOTO 4
!*
!     ------------------------------------------------------------------

!        3.       FIRST GUESS CHECK
!                 -----------------
!*
!           3.0   INITIALIZE FLAG VALUE

      IFLAG = NFLLIM(0)
!*
!           3.1   SETUP EQUATION WITH NORMALIZED ERRORS AND DEPARTURES

      ZLEFT  = (ZDEP/ZFGE)**2
      ZRIGHT = (ZFOE/ZFGE)**2 + 1.
      ZREJMOD = 1.0
!*
!           3.2   FIND FLAG VALUE FOR DIFFERENT VARIABLES

      FLAG_LOOP: DO JFLAG = 1, 3
!*
!              3.2.1   GEOPOTENTIAL

        IF(ICMVNM.EQ.NVNUMB( 3)) THEN
          ZRHSIDE = ZRIGHT*RMULZF(JFLAG)
!*
!              3.2.2   SURFACE PRESSURE

        ELSEIF(ICMVNM.EQ.NVNUMB(47)) THEN
          ZRHSIDE = ZRIGHT*RMULPS(JFLAG)
          IF(IOBTYP.EQ.NDRIBU) THEN
            ZREJMOD = 0.9
          ELSEIF(IOBTYP.EQ.NPAOB) THEN
            ZREJMOD = 0.7
          ENDIF
!*
!              3.2.3   THICKNESS
!                      - MODIFY REJECTION LIMITS BY ZFAC

        ELSEIF(ICMVNM.EQ.NVNUMB( 4)) THEN
          CALL MODRL(PREPORT,KRLN,KSQN,ZFAC)
          ZRHSIDE = ZRIGHT*RMULDZ(JFLAG)*ZFAC
!*
!              3.2.4   TEMPERATURE

        ELSEIF(ICMVNM.EQ.NVNUMB( 8) .OR. ICMVNM.EQ.NVNUMB(10)) THEN
          ZRHSIDE = ZRIGHT*RMULTF(JFLAG)
          IF(IOBTYP.EQ.NAIREP) THEN
            ZREJMOD = 1.6/1.3
          ENDIF
!*
!              3.2.5   SPECIFIC HUMIDITY

        ELSEIF(ICMVNM.EQ.NVNUMB(63)) THEN
          ZRHSIDE = ZRIGHT*RMULQF(JFLAG)
!*
!              3.2.6   RELATIVE HUMIDITY

        ELSEIF(ICMVNM.EQ.NVNUMB( 5) .OR. ICMVNM.EQ.NVNUMB( 7)) THEN
          ZRHSIDE = ZRIGHT*RMULRH(JFLAG)
!*
!              3.2.7   VARIABLE MISSING FROM F.G. TEST

        ELSE
          WRITE(NULOUT,'('' IN FGCHK: NO FG. DEFINITION FOR '',
     &          I2)') ICMVNM
          EXIT FLAG_LOOP
        ENDIF
!*
!           3.3   MODIFY FLAG LIMITS

        ZRHSIDE = ZRHSIDE*ZREJMOD
!*
!           3.4   EVALUATE EQUATION

        IF(ZLEFT .GT. ZRHSIDE) IFLAG = JFLAG
!*
!           3.5   CLOSE THE LOOP

      ENDDO FLAG_LOOP
!*
!           3.6   SET FIRST GUESS DATUM FLAG AND AN EVENT

      IF(IFLAG.GT.NFLLIM(0)) THEN
        CALL FLGDSE(PREPORT,KRLN,KSQN,'FIRST',IFLAG)
        CALL CHDEVE(PREPORT,KRLN,KSQN,ND1EVENT(10))
        IF(LSCDPR) THEN
          WRITE(NULOUT,'('' - F.G. CHECK FLAG '',I2,
     &          '' FOR OBSTYP '',I2,'' AT '',2(F7.2,1X),
     &          '' OBS. VARIABLE '',I3,'' OBS./F.G. '',2(F9.2,1X))')
     &          IFLAG,IOBTYP,ZOBLAT,ZOBLON,ICMVNM,Z,ZFG
        ENDIF
      ENDIF

!*
!     ------------------------------------------------------------------

!        4.       RETURN
!                 ------
 4    CONTINUE
      RETURN
      END SUBROUTINE FGCHK
