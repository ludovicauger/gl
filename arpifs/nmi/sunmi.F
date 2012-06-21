      SUBROUTINE SUNMI


      USE YOMARG   , ONLY : NARGS    ,UTSTEP   ,NUFLEV   ,NUSMAX
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMNMIA  , ONLY : FILTR    ,CNMTIDE  ,NLEX     ,NITNMI   ,
     &            NVMODF   ,NVMODF1  ,NVMODF2  ,NVMODM   ,NVMOD    ,
     &            NACUMTS  ,NACUMTF  ,NTIDLEN  ,NVMODT   ,NTIDL    ,
     &            NTIDMAX  ,NTIDMIN  ,NFILTM   ,NFILTN   ,NFILTV   ,
     &            NOPTMAR  ,NOPTEME  ,NOPTDIA  ,NXTIDE   ,RTACUMT  ,
     &            FILTPRD  ,LNMIRQ   ,LNMI     ,LNLNMI   ,LSTDNMI  ,
     &            LNMIDB   ,LEXTIDE  ,LTIDEDG  ,LTIDCEP  ,LTIDEME  ,
     &            LINITER  ,LACUMTND ,LRPIMP   ,LNPROJ   ,LRPROJ   ,
     &            LGPROJ   ,LFLTBAL  ,LIFILT   ,LTRANS   ,LSPNDG   ,
     &            LRGENE   ,LRSPSL   ,LCONMO   ,LCOIMP   ,LCOTYGR  ,
     &            LCOTYDB  ,LCOTYTD  ,LNOINI   ,LICONV   ,LNMIPR   ,
     &            LEULNMI  ,LNMIFF   ,LASSI
      USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LADJORO  ,LCVROSS  ,
     &            LOBSC1
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMVAR   , ONLY : LJC      ,LJCNMI   ,LJCNMTL
      USE YOMINI   , ONLY : NEINI

#ifdef DOC

!**** *SUNMI * - Routine to initialize the control common for NMI

!     Purpose.
!     --------
!           Initialize COMMON YOMNMIA.


!**   Interface.
!     ----------
!        *CALL* *SUNMI*

!        Explicit arguments : None.
!        --------------------

!        Implicit arguments :
!        --------------------
!              COMMON YOMNMIA
!              COMMON YOMARG

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original    : 87-10-15
!        Bill Heckley: 88-12-07 option to compute normal modes LCONMO
!        CLIVE TEMPERTON : 90-02-02 : ADD NVMOD FOR 3-D NMI
!        Bill Heckley: 90-06-14 options for diabatic initialization,
!                               filtering, and handling of tidal signal.
!        P. Marquet  : 91-04-01 NTIDL, LTIDEDG, FREQ2, FILTR,
!                               and options for computing LTYPxx arrays
!        Bill Heckley: 91-06-05 SET LCONMO IF FILTERING OR Jc IS REQUIRED
!        Bill Heckley: 91-10-10 SET SWITCHES IF 3/4-D VAR IF LCVROSS IS .T.
!        P. Marquet  : 91-10-15 NTIDMIN, LTIDEME, LTIDCEP
!        P. Marquet  : 91-05-11 YOMNMI --> (YOMNMIA and YOMNMIB)
!        D. Giard    : 92-01-16 some tests on LCONMO suppressed
!                               test on (LNMIDB,LEXTIDE,LSTDNMI) added
!                               tests on LEXTIDE, LNMIDB simplified
!        D. Giard    : 92-03-09 logical switch LNOINI added
!        Bill Heckley: 92-03    logical switch LVPROJ added
!        D. Giard    : 92-07-10 FILTER,REFHEI suppressed
!                               LICONV,NOPTMAR,NOPTEME,LNMIPR added
!        Bill Heckley: 93-02-02 logical switch LVPROJ removed
!                               logical switch LFLTBAL added
!        Bill Heckley: 93-03-04 Move NITNMI from SUCT0 to SUNMI
!        Bill Heckley: 93-??-?? add NVMODF,NVMODF1,NVMODF2
!        D. Giard    : 93-03-19 some additionnal tests
!        D. Giard    : 93-04-02 cleaning
!        R. El khatib: 93-02-09 control variable NEINI
!        D. Giard    : 93-04-27 LCOTYxx=.FALSE. if NEINI=0 or 2; output
!                               on NULOUT (argument KULOUT suppressed)
!        Modified by R. El Khatib  :93-05-06 Set-up through command line
!        D. Giard    : 93-05-13 test on LCOIMP/LRPIMP ; tests on NCONF ;
!                               case of 3d lnmi
!        C. Temperton: 93-11-01 changes and additions to ECMWF defaults
!        F.Rabier and J-N Thepaut 94-01-13 :
!                 a) ECMWF variational defaults
!                 b) switch to initialise increments (incremental 3d/4d)
!        D. Giard    : 94-01-09 corrections, NOPTDIA for diabatic terms
!        D. Giard    : 95-06-06 time-step for tendencies = RTACUMT
!        C. Temperton: 96-01-09 LASSI (adiabatic NMI of small scales only)
!        C. Temperton: 97-04-10 LASSI always TRUE at ECMWF for NCONF=1    
!                               (even when LOBSC1 is also TRUE)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
#include "namnmi.h"

!      -----------------------------------------------------------------

!        1.    Initialize YOMNMIA - Default values
!              ------------------------------------

! First, Meteo-France defaults
      IF (.NOT.LECMWF) THEN

!      1.1 General variables

        NITNMI = 3
        NVMOD  = 4
        NLEX   = 26
        DO J=1,50
          FILTR(J) = 0.50
        ENDDO
        RTACUMT= 900.
        LRPIMP = .FALSE.
        LRGENE = .FALSE.
        LTRANS = .FALSE.
        LNMIFF = .FALSE.
! initialization
        LNMIRQ = .FALSE.
        LNMI   = .FALSE.
        LNLNMI = .FALSE.
        LSTDNMI= .FALSE.
        LSPNDG = .FALSE.
        LRSPSL = .FALSE.
        LICONV = .FALSE.
        LEULNMI= .FALSE.
        LASSI  = .FALSE.
! projection
        LNPROJ = .FALSE.
        LRPROJ = .FALSE.
        LGPROJ = .FALSE.
! variational analysis filtering and balance
! (initialized in SUJG0 if NCONF/100=1)
        IF (NCONF/100.EQ.1) THEN
          NVMODF = -999
          NVMODF1= -999
          NVMODF2= -999
        ELSE
          NVMODF = NVMOD
          NVMODF1= NVMOD
          NVMODF2= NVMOD
        ENDIF
! computing help arrays
        LCONMO = .FALSE.
        LCOIMP = .FALSE.
        LCOTYGR= .FALSE.
        LCOTYDB= .FALSE.
        LCOTYTD= .FALSE.
        LNMIPR = .FALSE.

!      1.2 Diabatic initialization

        LNMIDB = .FALSE.
        NFILTM = 20
        NFILTN = 20
        NFILTV = NVMOD
        FILTPRD= 5.*3600.
        LEXTIDE= .FALSE.
        NTIDL  = 3
        NVMODT = NVMOD
        NOPTMAR= 1
        NOPTDIA= 1
! CEP scheme
        LTIDCEP= .FALSE.
        NACUMTS= 3
! The default value of NACUMTF is :
! NACUMTF= NINT( 2.*3600./RTACUMT + .499) + NACUMTS - 1
! But NACUMTF will be set to that value (if not changed in namelist) later,
! to avoid conflicts if both RTACUMT and NACUMTF are fixed by namelist.

        NACUMTF= NACUMTS
        NTIDMIN= 4
        NTIDMAX= 10
        CNMTIDE = 'oldtide'
! EMERAUDE scheme
        LTIDEME= .FALSE.
        NOPTEME= 1

!     Modifications if command line is used

        IF (NARGS.NE.0) THEN
          RTACUMT=UTSTEP
          LNMIRQ =.TRUE.
          LICONV =.TRUE.
          LNLNMI =.TRUE.
          LSTDNMI=.TRUE.
          LNMIFF =.TRUE.
          LNMIDB =.TRUE.
          LRPIMP =.TRUE.
          LRGENE =.TRUE.
          LTIDCEP=.TRUE.
          LCONMO =.TRUE.
          LCOIMP=.TRUE.
          NVMOD=4
          FILTR(1)=.50
          FILTR(2)=.40
          IF (NUFLEV.EQ.15) THEN
            FILTR(3)=.30
            FILTR(4)=.23
          ELSEIF (NUFLEV.EQ.21.OR.NUFLEV.EQ.24) THEN
            FILTR(3)=.30
            FILTR(4)=.25
          ELSEIF (NUFLEV.EQ.27.OR.NUFLEV.EQ.31) THEN
            FILTR(3)=.31
            FILTR(4)=.26
          ENDIF
          IF (NUSMAX.EQ.21) THEN
            NLEX=13
            NFILTM=10
            NFILTN=10
          ELSE
            NLEX=26
          ENDIF
        ENDIF

! Then, ECMWF defaults

      ELSE

!      1.3 General variables

        NITNMI = 2
        NVMOD  = 5
        NLEX   = 21
        NTIDL  = 3
        DO J=1,50
          FILTR(J) = 0.50
        ENDDO
        RTACUMT= 900.
        LRPIMP = .TRUE.
        LRGENE = .TRUE.
        LTRANS = .FALSE.
        LNMIFF = .FALSE.
! initialization
        LNMIRQ = .TRUE.
        LNMI   = .FALSE.
        LNLNMI = .TRUE.
        LSTDNMI= .FALSE.
        LEULNMI= .TRUE.
        LSPNDG = .FALSE.
        LRSPSL = .TRUE.
        LICONV = .FALSE.
        IF (NCONF.EQ.1) THEN
          LASSI = .TRUE.
        ELSE
          LASSI = .FALSE.
        ENDIF
! projection
        LNPROJ = .FALSE.
        LRPROJ = .FALSE.
        LGPROJ = .FALSE.
! variational analysis filtering and balance (initialised in SUJG0)
        NVMODF = -999
        NVMODF1= -999
        NVMODF2= -999
! computing help arrays
        LCONMO = .TRUE.
        LCOIMP = .TRUE.
        LCOTYGR= .FALSE.
        LCOTYDB= .FALSE.
        LCOTYTD= .FALSE.
        LNMIPR = .FALSE.

!      1.4 Diabatic initialization

        LNMIDB = .FALSE.
        NFILTM = 19
        NFILTN = 19
        NFILTV = NVMOD
        FILTPRD= 5.*3600.
        LEXTIDE= .TRUE.
        NVMODT = NVMOD
        NOPTMAR= 1
        NOPTDIA= 4
! CEP scheme
        LTIDCEP= .TRUE.
        NACUMTS= 3
! The default value of NACUMTF is :
! NACUMTF= NINT( 2.*3600./RTACUMT + .499) + NACUMTS - 1
! But NACUMTF will be set to that value (if not changed in namelist) later,
! to avoid conflicts if both RTACUMT and NACUMTF are fixed by namelist.

        NACUMTF= NACUMTS
        NTIDMIN= 4
        NTIDMAX= 10
        CNMTIDE = 'oldtide'
! EMERAUDE scheme
        LTIDEME= .FALSE.
        NOPTEME= 1

      ENDIF

!      1.5 Internal variables

      LNOINI  = .FALSE.
      LINITER = .FALSE.
      LACUMTND= .FALSE.
      LFLTBAL = .FALSE.
      LIFILT  = .FALSE.
      LTIDEDG = .FALSE.
      NTIDLEN = 40
      NXTIDE = 1
      IF (.NOT.LECMWF) NVMODM = NVMOD

      IACUMTS = NACUMTS
      IACUMTF = NACUMTF
      LL1     = .FALSE.
      LL2     = .FALSE.
      LL3     = .FALSE.
      LL4     = .FALSE.
      LL5     = .FALSE.
      LL6     = .FALSE.
      LL2D    = .FALSE.
      LL3D    = .FALSE.

!     ------------------------------------------------------------------

!*       2.    Modify default values - Read NAMNMI
!              -----------------------------------


!        2.1   Read namelist

      CALL POSNAM(NULNAM,'NAMNMI')
      READ(NULNAM,NAMNMI)

!     ------------------------------------------------------------------

!*       3.    Modify values as appropriate.
!              -----------------------------


!      3.0 Will normal modes be used ?

! NEINI : 0   NO INITIALIZATION
!         1   NORMAL MODE INITIALIZATION
!         2   DIGITAL FILTER INITIALIZATION ; NORMAL MODES ARE NOT USED
!         3   NO INITIALIZATION BUT NORMAL MODES ARE USED
!         4   DIGITAL FILTER INITIALIZATION ; NORMAL MODES ARE USED

      IF (NEINI.EQ.0.OR.NEINI.EQ.2) THEN
        LNOINI = .TRUE.
        LCONMO = .FALSE.
        LCOIMP = .FALSE.
        LCOTYGR= .FALSE.
        LCOTYDB= .FALSE.
        LCOTYTD= .FALSE.
        LNMIRQ = .FALSE.
        LJCNMI = .FALSE.
        LJCNMTL= .FALSE.
        LNPROJ = .FALSE.
        LNMIDB = .FALSE.
        LEXTIDE= .FALSE.
        NITNMI = 0
        NVMOD = 0

        WRITE(UNIT=NULOUT,FMT='(/,
     &     '' YOMNMIA VARIABLES MODIFIED BY SUNMI'')')
 
        WRITE(UNIT=NULOUT,FMT=
     &   '('' LNOINI='',L2,'' LCONMO='',L2,'' LCOIMP='',L2,
     &   '' LCOTYGR='',L2,'' LCOTYDB='',L2,'' LCOTYTD='',L2,
     &   '' LNMIRQ='',L2,'' LJCNMI='',L2,'' LJCNMTL='',L2,
     &   '' LNPROJ='',L2,'' NITNMI='',I4,'' NVMOD'',I6)')
     &   LNOINI,LCONMO,LCOIMP,LCOTYGR,LCOTYDB,LCOTYTD,LNMIRQ,LJCNMI,
     &   LJCNMTL,LNPROJ,NITNMI,NVMOD

        RETURN
      ELSE
        IF (NEINI.EQ.3.OR.NEINI.EQ.4) THEN
          LNMIRQ = .FALSE.
          LNPROJ = .FALSE.
        ENDIF
      ENDIF

!      3.1 Stupid values --> abor1

      IF (NVMOD.LT.1.OR.NVMOD.GT.50.OR.NLEX.LT.0)
     &   CALL ABOR1(' NAMNMI : STUPID VALUE FOR NVMOD OR NLEX')
      ZFILT = 0.
      DO J=1,NVMOD
        ZFILT = MAX (ZFILT,FILTR(J))
      ENDDO
      IF (ZFILT.EQ.0.)
     &   CALL ABOR1(' NAMNMI : STUPID VALUES IN FILTR')
      IF (RTACUMT.LE.0. .AND. (NEINI.EQ.1.OR.NEINI.EQ.2))
     &   CALL ABOR1(' NAMNMI : STUPID VALUE FOR TIME-STEP (RTACUMT)')
      IF (LNMIDB) THEN
        IF (NFILTV.LT.1.OR.NFILTM.LT.0.OR.NFILTN.LT.0.OR.FILTPRD.LE.0.)
     &   CALL ABOR1(
     &   ' NAMNMI : STUPID VALUE FOR NFILTV, NFILTM, NFILTN OR FILTPRD')
        IF (LEXTIDE .AND. (NVMODT.LT.1.OR.NTIDL.LT.0))
     &   CALL ABOR1(' NAMNMI : STUPID VALUE FOR NVMODT OR NTIDL')
      ENDIF

!      3.2 Initialization requested

! configuration
      LL2D=NCONF.EQ.201.OR.NCONF.EQ.121
     & .OR.NCONF.EQ.421.OR.NCONF.EQ.521.OR.NCONF.EQ.621
     & .OR.NCONF.EQ.821
      LL3D=NCONF.EQ.1.OR.NCONF.EQ.101.OR.NCONF.EQ.151.OR.NCONF.EQ.131
     & .OR.NCONF.EQ.401.OR.NCONF.EQ.501.OR.NCONF.EQ.601.OR.NCONF.EQ.801
     & .OR.NCONF.EQ.351

      IF (LNMIRQ.OR.NCONF.EQ.131) THEN

! check configuration
        IF (.NOT.(LL2D.OR.LL3D))
     &   CALL ABOR1(' NMI NOT CODED FOR THIS CONFIGURATION !')

        LNPROJ = .FALSE.
! LASSI --> adiabatic, implicit
        IF (LASSI) THEN
          LNMIDB = .FALSE.
          LEXTIDE= .FALSE.
          LRPIMP = .TRUE.
          LRSPSL = .FALSE.
          NLEX   = 0
        ENDIF
! nonlinear NMI
        IF (LNLNMI) THEN

          LNMI = .FALSE.
          IF (.NOT.LRGENE .OR. NCONF.NE.1) LICONV = .FALSE.
          IF (NITNMI.LT.1 .AND. .NOT.LICONV.AND..NOT.LADJORO)
     &     CALL ABOR1(' NNMI : AT LEAST 1 ITERATION REQUIRED !')
! pure implicit scheme --> adiabatic
          IF (LRPIMP.AND.NLEX.EQ.0) THEN
            IF (LNMIDB) LL1 = .TRUE.
            LNMIDB = .FALSE.
            LEXTIDE= .FALSE.
          ENDIF
! 2d nnmi --> adiabatic
          IF (LL2D) THEN
            IF (LSLAG) LEULNMI=.TRUE.
            IF (LNMIDB.OR.LEXTIDE.OR.LRSPSL) LL4 = .TRUE.
            LNMIDB = .FALSE.
            LEXTIDE= .FALSE.
            LRSPSL = .FALSE.
          ENDIF
! diabatic scheme
          IF (LNMIDB) THEN
            LSTDNMI = .TRUE.
! diabatic modes
            IF (NOPTDIA.EQ.1.OR.NOPTDIA.EQ.2) THEN
              NFILTM  = MIN (NFILTM,NFILTN)
              NLEX    = MAX (NLEX,NFILTN)
            ELSEIF (NOPTDIA.EQ.3.OR.NOPTDIA.EQ.4) THEN
              NLEX = MAX(NLEX,NFILTM+NFILTN)
            ELSE
              CALL ABOR1(' NAMNMI : UNKNOWN OPTION NOPTDIA')
            ENDIF
            NFILTV  = MIN (NFILTV,NVMOD)
            ZPRDX = 0.
            DO J=1,NVMOD
              ZPRDX = MAX (ZPRDX,12.*3600./FILTR(J))
            ENDDO
            IF (FILTPRD.GT.ZPRDX) LL2 = .TRUE.
! CEP scheme
            IF (LTIDCEP) THEN
              LTIDEME = .FALSE.
              IF ( NACUMTS.EQ.IACUMTS.AND.NACUMTF.EQ.IACUMTF ) THEN
!  NACUMTS and NACUMTF have kept their default values,
!  priority to the definition through RTACUMT :
                NACUMTF = NINT(2.*3600./RTACUMT+.499) + NACUMTS-1
              ELSE
!  NACUMTS and NACUMTF have been changed in the NAMELIST,
!  an accumulation from step NACUMTS-1 to step NACUMTF-1
!  with a time step of RTACUMT will be made ...
                NACUMTS = MAX (NACUMTS,1)
                NACUMTF = MAX (NACUMTF,NACUMTS)
              ENDIF
! EMERAUDE scheme
            ELSEIF (LTIDEME) THEN
              IF (NOPTEME.GT.3.OR.NOPTEME.LT.1)
     &         CALL ABOR1(' NAMNMI : UNKNOWN OPTION NOPTEME')
! diabatic scheme not chosen --> abor1
            ELSEIF(NCONF.NE.131) THEN
              CALL ABOR1(' NAMNMI : DIABATIC SCHEME NOT CHOSEN')
            ENDIF
! exclusion of tidal waves
            IF (LEXTIDE) THEN
              NVMODT = MIN (NVMODT,NFILTV)
              IF (NFILTM.LT.2)
     &         CALL ABOR1(' NAMNMI : NFILTM TOO LOW FOR LEXTIDE')
              IF (NOPTDIA.EQ.1.OR.NOPTDIA.EQ.2) THEN
                NTIDL = MIN (NTIDL,NFILTN-2)
              ELSEIF (NOPTDIA.EQ.3.OR.NOPTDIA.EQ.4) THEN
                NTIDL = MIN (NTIDL,NFILTN)
              ENDIF
              IF (LTIDCEP) THEN
                NTIDMIN = MAX (NTIDMIN,4)
                NTIDMIN = NTIDMIN - MOD (NTIDMIN,4)
                NTIDMAX = MAX (NTIDMAX,NTIDMIN/4)
              ENDIF
            ENDIF
! adiabatic scheme --> no exclusion of tidal waves
          ELSE
            IF (LEXTIDE) LL3 = .TRUE.
            LEXTIDE = .FALSE.
          ENDIF
! linear NMI --> adiabatic
        ELSEIF (LNMI) THEN
          LNMIDB  = .FALSE.
          LEXTIDE = .FALSE.
! 3d lnmi performed with LNPROJ=LRPROJ=.TRUE.
          IF (LL3D) THEN
            LL5 = .TRUE.
            LNMIRQ = .FALSE.
            LNPROJ = .TRUE.
            LRPROJ = .TRUE.
          ENDIF
! neither nonlinear nor linear NMI --> abor1
        ELSE
          CALL ABOR1(' NAMNMI : TYPE OF INITIALIZATION NOT CHOSEN')
        ENDIF
      ENDIF

!      3.3 Projection requested

      IF (LNPROJ) THEN
        IF (LL2D)
     &   CALL ABOR1(' PROJECTION PERFORMED WITH LNMI IF 2D !')
        NFILTV  = MIN (NFILTV,NVMOD)
        LNMIDB  = .FALSE.
        LEXTIDE = .FALSE.
        IF (.NOT.LRPROJ.AND..NOT.LGPROJ)
     &   CALL ABOR1(' NAMNMI : TYPE OF PROJECTION NOT CHOSEN')
      ENDIF

!      3.4 General

      IF (NEINI.EQ.1 .AND. .NOT.(LNMIRQ.OR.LNPROJ)) LL6=.TRUE.
      IF (.NOT.LRPIMP) LCOIMP=.FALSE.
! Checking NVMODF,NVMODF1,NVMODF2
      IF (NCONF/100.NE.1) THEN
        NVMODF = NVMOD
        NVMODF1= NVMOD
        NVMODF2= NVMOD
      ENDIF
! NVMODM can be changed in SUJG0 if NCONF/100=1
      NVMODM = NVMOD

!      3.5 Variational configurations

      IF (LJC) LNOINI = .FALSE.

!     COMPUTATION OF THE MODES IS NEEDED FOR Jc IN 3&4-D VAR
      IF ((NCONF.EQ.151.OR.NCONF.EQ.101.OR.NCONF.EQ.131) .AND. LJC) THEN
        IF (.NOT.LRPIMP .OR. (LRPIMP.AND.NLEX.GT.0)) LCONMO=.TRUE.
        IF (LRPIMP) LCOIMP=.TRUE.
      ENDIF

!     NMI MUST BE USED IN 3/4-D VAR FOR LCVROSS=.TRUE.
      IF ( (NCONF.EQ.151.OR.NCONF.EQ.101.OR.NCONF.EQ.131) .AND.
     &    LCVROSS ) THEN
        IF (.NOT.LRPIMP .OR. (LRPIMP.AND.NLEX.GT.0)) LCONMO=.TRUE.
        IF (LRPIMP) LCOIMP=.TRUE.
        LNMIRQ = .TRUE.
        LNLNMI = .TRUE.
        LNMI  = .FALSE.
      ENDIF

!     NMI MUST BE USED IN 3/4-D VAR (HIGH RESOLUTION COMP.)
!     FOR LADJORO=.TRUE.
      IF ( NCONF.EQ.1 .AND.LOBSC1.AND.
     &    LADJORO ) THEN
        IF (.NOT.LRPIMP .OR. (LRPIMP.AND.NLEX.GT.0)) LCONMO=.TRUE.
        IF (LRPIMP) LCOIMP=.TRUE.
        LNMIRQ = .TRUE.
        LNLNMI = .TRUE.
        LNMI  = .FALSE.
      ENDIF

!     ------------------------------------------------------------------

!*       4.    Print final values and warnings
!              -------------------------------


      WRITE(UNIT=NULOUT,FMT='(/,'' COMMON YOMNMIA'')')

!      4.1 Final namelist

      WRITE(UNIT=NULOUT,FMT=
     &'('' LRPIMP='',L2,'' LRGENE='',L2,
     &  '' LTRANS='',L2,'' LNMIFF='',L2)')
     & LRPIMP,LRGENE,LTRANS,LNMIFF

      WRITE(UNIT=NULOUT,FMT=
     &'('' LNMIRQ='',L2,'' LNMI='',L2,'' LNLNMI='',L2,
     &  '' LASSI='',L2,'' LSTDNMI='',L2,'' LEULNMI='',L2,
     &  '' LSPNDG='',L2,'' LRSPSL='',L2,'' LICONV='',L2)')
     & LNMIRQ,LNMI,LNLNMI,LASSI,LSTDNMI,LEULNMI,LSPNDG,LRSPSL,LICONV

      WRITE(UNIT=NULOUT,FMT=
     &'('' LNMIDB='',L2,'' LEXTIDE='',L2,
     &  '' LTIDCEP='',L2,'' LTIDEME='',L2)')
     & LNMIDB,LEXTIDE,LTIDCEP,LTIDEME

      WRITE(UNIT=NULOUT,FMT=
     &'('' LNPROJ='',L2,'' LRPROJ='',L2,'' LGPROJ='',L2)')
     & LNPROJ,LRPROJ,LGPROJ

      WRITE(UNIT=NULOUT,FMT=
     &'('' LCONMO='',L2,'' LCOIMP='',L2,'' LCOTYGR='',L2,
     &  '' LCOTYDB='',L2,'' LCOTYTD='',L2,'' LNMIPR='',L2)')
     & LCONMO,LCOIMP,LCOTYGR,LCOTYDB,LCOTYTD,LNMIPR

      WRITE(UNIT=NULOUT,FMT='('' FILTR(1:NVMOD) :  '',
     &      5(10(1X,F7.3),/) )') (FILTR(J),J=1,NVMOD)

      WRITE(UNIT=NULOUT,FMT=
     &'('' NVMOD='',I3,'' NLEX='',I3,'' NITNMI='',I3,
     &  '' NVMODF='',I4,'' NVMODF1='',I4,'' NVMODF2='',I4)')
     & NVMOD,NLEX,NITNMI,NVMODF,NVMODF1,NVMODF2

      WRITE(UNIT=NULOUT,FMT=
     &'('' NFILTV='',I3,'' NFILTM='',I3,'' NFILTN='',I3,
     &  '' FILTPRD='',G12.6,'' NOPTEME='',I2,'' NOPTDIA='',I2)')
     & NFILTV,NFILTM,NFILTN,FILTPRD,NOPTEME,NOPTDIA

      WRITE(UNIT=NULOUT,FMT=
     &'('' NVMODT='',I3,'' NTIDL='',I3,'' NOPTMAR='',I2)')
     & NVMODT,NTIDL,NOPTMAR

      WRITE(UNIT=NULOUT,FMT=
     &'('' RTACUMT='',F8.2,'' NACUMTS='',I2,'' NACUMTF='',I2,
     &  '' NTIDMIN='',I3,'' NTIDMAX='',I3)')
     & RTACUMT,NACUMTS,NACUMTF,NTIDMIN,NTIDMAX

!      4.2 Description of choice

      IF (LCONMO) THEN
        WRITE(NULOUT,'(A)')
     &   ' ',' *** EXPLICIT NORMAL MODES WILL FIRST BE COMPUTED ***'
        IF (LNMIPR) THEN
          WRITE(NULOUT,'(A)') '  THEIR FREQUENCIES WILL BE PRINTED'
        ELSE
          WRITE(NULOUT,'(A)') '  THEIR FREQUENCIES WON''T BE PRINTED'
        ENDIF
      ELSE
        WRITE(NULOUT,'(A)')
     &   ' ',' *** EXPLICIT NORMAL MODES WILL BE READ ON FILES  ***'
        IF (LCOTYGR.OR.LCOTYDB.OR.LCOTYTD) THEN
          WRITE(NULOUT,'(A)')
     &     ' *** EXPLICIT TYPE ARRAY WILL BE COMPUTED  ***'
        ELSE
          WRITE(NULOUT,'(A)')
     &     ' *** EXPLICIT TYPE ARRAY WILL BE READ ON FILES  ***'
        ENDIF
      ENDIF
      IF (LCOIMP) THEN
        WRITE(NULOUT,'(A)')
     &   ' *** IMPLICIT OPERATORS WILL BE COMPUTED ***'
      ELSEIF (LRPIMP) THEN
        WRITE(NULOUT,'(A)')
     &   ' *** IMPLICIT OPERATORS WILL BE READ ON FILES  ***'
      ENDIF

      WRITE(NULOUT,'(A)') ' ','     INITIALIZATION PARAMETERS'
      WRITE(NULOUT,'(A,I3)') ' NUMBER OF VERTICAL MODES ',NVMOD
      WRITE(NULOUT,'(A,L2)')
     &   ' SWITCH FOR PARTIALLY IMPLICIT INITIALIZATION ',LRPIMP
      IF (LRPIMP) THEN
        WRITE(NULOUT,'(A,I3)')
     &   ' WAVENUMBER LIMIT FOR EXPLICIT INITIALIZATION ',NLEX
      ELSEIF (LTRANS) THEN
        WRITE(NULOUT,
     &   '('' EXPLICIT NORMAL MODES WILL BE COMPUTED ON THE '',
     &   ''TRANSFORMED SPHERE, IF POSSIBLE'')')
      ENDIF
      IF (LNMIFF) THEN
        WRITE(NULOUT,'(A)')
     &   ' EXPLICIT MODES ARE DIVIDED IN FAST / SLOW MODES '
      ELSE
        WRITE(NULOUT,'(A)')
     &   ' EXPLICIT MODES ARE DIVIDED IN GRAVITY / ROSSBY MODES '
      ENDIF
      IF (LRGENE) WRITE(NULOUT,'(A)')
     &   ' THE ENERGY IN THE GRAVITY PART WILL BE COMPUTED'

      IF (LNMIRQ) THEN
        WRITE(NULOUT,'(A)')
     &   ' ','     NORMAL MODE INITIALIZATION WILL BE CARRIED OUT.'
        IF (LNLNMI) THEN
          WRITE(NULOUT,'(A)') ' INITIALIZATION IS NON-LINEAR'
          WRITE(NULOUT,'(A,I3)') ' NUMBER OF ITERATIONS ',NITNMI
          IF (LASSI) WRITE(NULOUT,'(A)')
     &     ' ADIABATIC NMI OF SMALL SCALES ONLY'
          IF (LSPNDG) WRITE(NULOUT,'(A)')
     &     ' A SPECTRAL DIAGNOSTIC WILL BE MADE AT EACH ITERATION'
          IF (LRSPSL) THEN
            WRITE(NULOUT,'('' SURFACE PRESSURE WILL BE RESTORED''
     &       ,'' ON ALL BUT THE LAST ITERATION'')')
          ELSE
            WRITE(NULOUT,'(A)')
     &       ' SURFACE PRESSURE WILL NOT BE RESTORED'
          ENDIF
          IF (LSLAG) THEN
            IF (LEULNMI) THEN
              WRITE(NULOUT,'(A)')
     &         ' EULERIAN DYNAMICAL TENDENCIES WILL BE USED'
            ELSE
              WRITE(NULOUT,'('' TIME STEP FOR TENDENCIES = '',
     &         G14.7)')  RTACUMT
            ENDIF
          ENDIF
          IF (LICONV) WRITE(NULOUT,
     &     '('' AN ADDITIONNAL, DUMMY ITERATION WILL BE PERFORMED,''
     &     ,'' TO TEST CONVERGENCE'')')

          IF (LNMIDB) THEN
            WRITE(NULOUT,'(A)') ' ','     DIABATIC INITIALIZATION'
            IF (LTIDCEP.OR.(LTIDEME.AND.NOPTEME.EQ.3)) THEN
              IF (NOPTDIA.EQ.1.OR.NOPTDIA.EQ.2) THEN
                WRITE(NULOUT,'('' PROJECTION OF DIABATIC TENDENCIES''
     &           ,'' UP TO ZONAL WAVENUMBER '',I3
     &           ,'' AND TOTAL WAVENUMBER'',I3,/
     &           ,'' FOR MODES WITH A FREE PERIOD OF '',G10.4
     &           ,'' OR LONGER ;'',I3,'' VERTICAL MODES ARE KEPT'')')
     &           NFILTM,NFILTN,FILTPRD,NFILTV
              ELSEIF (NOPTDIA.EQ.3.OR.NOPTDIA.EQ.4) THEN
                WRITE(NULOUT,'('' PROJECTION OF DIABATIC TENDENCIES''
     &           ,'' UP TO ZONAL WAVENUMBER '',I3
     &           ,'' AND MERIDIONAL WAVENUMBER'',I3,/
     &           ,'' FOR MODES WITH A FREE PERIOD OF '',G10.4
     &           ,'' OR LONGER ;'',I3,'' VERTICAL MODES ARE KEPT'')')
     &           NFILTM,NFILTN,FILTPRD,NFILTV
              ENDIF
            ENDIF
            IF (LTIDCEP) THEN
              WRITE(NULOUT,'(A)') ' THE CEP SCHEME WILL BE USED'
              WRITE(NULOUT,'('' TIME STEP FOR ACCUMULATION OF ''
     &         ,''DIABATIC TENDENCIES = '',G14.7)') RTACUMT
              WRITE(NULOUT,'('' TENDENCIES WILL BE ACCUMULATED FROM''
     &         ,'' STEP '',I2,'' TO STEP '',I2)') NACUMTS-1,NACUMTF-1
            ENDIF
            IF (LTIDEME) THEN
              WRITE(NULOUT,'(A)')' THE EMERAUDE SCHEME WILL BE USED'
              WRITE(NULOUT,'('' TIME STEP FOR COMPUTATION OF ''
     &         ,''TOTAL TENDENCIES = '',F8.2)') RTACUMT
              IF (NOPTEME.EQ.1) WRITE(NULOUT,
     &         '('' AT THE LAST ITERATION, TOTAL TENDENCIES WILL '',
     &         ''BE PROJECTED ON EXPL. AND IMPL. GRAVITY MODES'')')
              IF (NOPTEME.EQ.2) WRITE(NULOUT,
     &         '('' AT THE LAST ITERATION, TOTAL TENDENCIES WILL '',
     &         ''BE PROJECTED ON EXPLICIT GRAVITY MODES'')')
              IF (NOPTEME.EQ.3) WRITE(NULOUT,
     &         '('' AT THE LAST ITERATION, TOTAL TENDENCIES WILL '',
     &         ''BE PROJECTED ON EXPLICIT DIABATIC GRAVITY MODES'')')
            ENDIF
            IF (LEXTIDE) THEN
              WRITE(NULOUT,'('' TIDAL SIGNAL WILL BE EXCLUDED'',
     &         '' FROM THE INITIALIZATION,'')')
              IF (LTIDCEP) THEN
                WRITE(NULOUT,'(A)')' WITH THE CEPMMT METHOD'
              ELSEIF(LTIDEME) THEN
                WRITE(NULOUT,'(A)')' WITH THE EMERAUDE METHOD'
              ENDIF
              WRITE(NULOUT,'(I2,'' MERIDIONAL WAVENUMBERS AND'',I2,
     &         '' VERTICAL MODES ARE CONSIDERED'')') NTIDL,NVMODT
              IF (NOPTDIA.EQ.1.OR.NOPTDIA.EQ.3)  WRITE(NULOUT,FMT=
     &         '('' THE TIDAL FILE CONTAINS TENDENCIES'')')
              IF (NOPTDIA.EQ.2.OR.NOPTDIA.EQ.4)  WRITE(NULOUT,FMT=
     &         '('' THE TIDAL FILE CONTAINS INCREMENTS'')')
            ELSE
              WRITE(NULOUT,'('' TIDAL SIGNAL WILL NOT BE EXCLUDED'',
     &         '' FROM THE INITIALIZATION'')')
            ENDIF
          ELSE
            WRITE(NULOUT,'(A)') ' ','     ADIABATIC INITIALIZATION'
          ENDIF

        ELSE
          WRITE(NULOUT,'(A)')
     &     ' INITIALIZATION IS LINEAR AND ADIABATIC (2D)'
        ENDIF
      ENDIF

      IF (LNPROJ) THEN
        WRITE(NULOUT,'(A)')
     &   ' ','     INITIALIZATION WILL NOT BE CARRIED OUT,',
     &   ' BUT FIELDS WILL BE FILTERED BY PROJECTION ON TO NORMAL MODES'
        IF (LRPROJ.AND.LGPROJ) THEN
          WRITE(NULOUT,'(A)')
     &     ' FIELDS WILL BE PROJECTED ONTO BOTH ROSSBY AND GRAVITY 
     &  MODES'
        ELSEIF (LRPROJ) THEN
          WRITE(NULOUT,'(A)')
     &     ' FIELDS WILL BE PROJECTED ONTO ROSSBY MODES ALONE'
        ELSEIF (LGPROJ) THEN
          WRITE(NULOUT,'(A)')
     &     ' FIELDS WILL BE PROJECTED ONTO GRAVITY MODES ALONE'
        ENDIF
      ENDIF

!      4.3 Warnings

      IF (LL1) WRITE(NULOUT,'(A)')
     &   ' !! A PURE IMPLICIT SCHEME IS ADIABATIC !!'
      IF (LL2) WRITE(NULOUT,'(A)')
     &   ' !! THE SCHEME WILL BE ADIABATIC, FOR FILTPRD IS TOO LARGE !!'
      IF (LL3) WRITE(NULOUT,'(A)')
     &   ' !! TIDAL SIGNAL CANNOT BE EXCLUDED IN AN ADIABATIC SCHEME !!'
      IF (LL4) WRITE(NULOUT,'(A)')
     &   ' !! SOME OPTIONS ARE NOT AVAILABLE FOR 2D NNMI !!'
      IF (LL5) WRITE(NULOUT,'(A)')
     &   ' !! 3D LNMI REQUIRES LNPROJ=LRPROJ=.TRUE., NOT LNMIRQ !!'
      IF (LL6) WRITE(NULOUT,'(A)')
     &   ' !! NEINI=1 BUT NO NMI REQUESTED !!'

      WRITE(NULOUT,'(A)') ' '

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*       5.    EXAMPLES OF NAMELISTS :
!              -----------------------


!    +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!       Mixed explicit/implicit 3D diabatic NNMI, for a streched     :
!     model, with an exlusion of the tides using the CEPMMT's method :
!    +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!----------------
! &NAMCT0
!    LECMWF = .F. : check defaults else !
!    NCONF  = 1   : a direct 3D model is required.
!    NSTOP  = 3   : there will be 3 time steps after the NMI.
!     .......
! &END
!----------------
! &NAMDIM
!    NDGL   = 192 : number of points (latitude).
!    NDGLON = 384 : number of points (longitude).
!    NFLEVG =  21 : number of levels for the 3D model.
!    NSMAX  = 127 : the truncation of the 3D model (transformed sphere).
!    NTMAX  = 129 : the truncation for tendencies (transformed sphere).
!    NCMAX  = 511 : large implicit and mixed trunc. on the real geog. sphere.
!    NXMAX  =  30 : small explicit truncation on the real geographic sphere.
!     .......
! &END
!----------------
! &NAMGEM
!    RSTRET  = 3.5  : the stretching factor for the stretched model.
!    RMUCEN  = xx.x : sinus of the latitude of the pole of interest.
!    RLOCEN  = xx.x : longitude of the pole of interest (in radiant).
!    NSTTYP  =  2   : the pole is tilted.
!     .......
! &END
!----------------

! &NAMNMI

!     LNMIRQ=.TRUE.     : a NNMI is required.
!     LSTDNMI=.TRUE.    : the standard NNMI is required (call to CNMI in CNT3,
!                         otherwise CMAC is called in CNT3)

!     LCONMO =.????.    | if it is TRUE  :  the operators are computed and
!     LCOTYGR=.????.    |                   written on units 61 to 65 (YOMLUN).
!     LCOTYDB=.????.    | if it is FALSE :  the operators are read on units
!     LCOTYTD=.????.    |                   61 to 65 (YOMLUN), if they have
!     LCOIMP =.????.    |                   been previously computed and stored.

!     NITNMI = 2        : 2 iterations of NMI scheme before the run of the model
!     NVMOD  =  4       : only the 4 first vertical modes will be initialized.
!                         (highest equivalent depth)
!     LNMIFF = .TRUE.   : the gravity/Rossby modes are distinguished
!                         purely on the basis of their frequencies
!     FILTR(1)=0.50     |
!     FILTR(2)=0.40     | to define the cut off values for the definition of
!     FILTR(3)=0.30     | the gravity/Rossby components, these values can
!     FILTR(4)=0.25     | therefore be different for the various vertical modes.

!     LNLNMI = .TRUE.   : the NMI will be non-linear.
!     LTRANS = .FALSE.  : the NNMI will not be realized on the transformed sph.
!                        (the method of the appendix of Courtier-Geleyn 1988
!                         is not used).
!     LRPIMP = .TRUE.   : the NNMI will be partially implicit (mixed scheme).
!                       | the implicit increments are retained for n>20,
!     NLEX   =   25     | the explicit increments are retained for n<=25
!                       | the implicit increments are retained for n>25,
!     LSPNDG = .FALSE.  : the spectral diagnostic is not req. after each iter.
!     LRGENE = .TRUE.   : the energy in the gravity part is computed and written
!                         for each mode and at each iteration of the NNMI.

!     LNMIDB  = .TRUE.      :  diabatic tendencies are included
!     LTIDCEP = .TRUE.      :  the CEPMMT method is used.

!     NACUMTS =   3   :  first time step of the accumulation.
!     NACUMTF =  30   :  last  time step of the accumulation.
!     RTACUMT = 210.  :  length in second of the time step of the diab run.
!                       (it is possible to define this RUN of the model
!                        either with NACUMTS and RTACUMT (total time of 2 hours)
!                        or     with NACUMTS and NACUMTS (time step of RTACUMT)

!     NOPTDIA= 1          : triangular truncation, tendencies in the tidal file
!     NFILTN  = 20        : maximum total wavenumber for physical tendencies.
!     NFILTM  = 20        : maximum zonal      wavenumber for phys. tend.
!     NFILTV  =  4        : diab. NNMI for the vertical modes from 1 to 4.
!     FILTPRD =  5.*3600. : minimum value of the real frequency (in seconds) for
!                           defining the subset of diabatic tendencies.

!     LEXTIDE = .TRUE.  : the tidal components are excluded of the NNMI scheme.
!     NVMODT  =  4      : tidals excluded for the vertical modes 1 to 4
!     NTIDL   =  3      : zonal wave numbers 1 and 2,
!                         merid. wave numbers from 0 to 3 (l=n-m from 0 to 3)
!     NTIDMAX = 10      : the tidal file NTIDE contains a maximum of 10 days
!                         (with 4 assimilation cycles per day)
!     NTIDMIN =  4      : a minimum of 4 cycles is required to really exclude
!                         the tidals with the CEPMMT method.

! &END

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUNMI
