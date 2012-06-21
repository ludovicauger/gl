!OCL SCALAR
      SUBROUTINE SUCT0(KULOUT)


      USE YOMARG   , ONLY : NUCONF   ,NUSTOP   ,NUECMWF  ,NUSLAG   ,
     &            NARGS    ,CUNMEXP  ,LUELAM   ,UGEMU    ,UTSTEP   ,
     &            NUSMAX   ,NUQUAD   ,USTRET
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
      USE YOMOP    , ONLY : CFPATH
      USE YOMCT0   , ONLY : JPNPST   ,NPOSTS   ,NHISTS   ,NPISPS   ,
     &            NGDITS   ,NSDITS   ,NDHFGTS  ,NDHFZTS  ,NDHFDTS  ,
     &            NDHPTS   ,NMASSCONS,CNMEXP   ,CFPNCF   ,CFCLASS  ,
     &            CTYPE    ,CNPPATH  ,CFDIRLST ,CNDISPP  ,LFPART2  ,
     &            NFRPLT   ,NCONF    ,NTASKS   ,NSPACE   ,NTRALO   ,
     &            NCYCLE   ,NFFTCR   ,NSTART   ,NSTOP    ,NTSPL    ,
     &            NQUAD    ,N2DINI   ,NSPPR    ,NFRPOS   ,NFRISP   ,
     &            NFRHIS   ,N3DINI   ,NFRGDI   ,NFRSDI   ,NCNTVAR  ,
     &            NFRDHFG  ,NFRDHFZ  ,NFRDHFD  ,NFRDHP   ,NDISPL   ,
     &            NFRCO    ,NOPGMR   ,NPROCB   ,NPRINTLEV,NI0      ,
     &            NI1      ,NFRMASSCON,LCRAYPVP ,LMLTSK   ,LNF      ,
     &            LNOR     ,LFDBOP   ,LMPLOT   ,LGRBOP   ,LIOLPOL  ,
     &            LIOFOU1  ,LIOFOU2  ,LIOTMDT  ,LIODTND  ,LIOFOU15 ,
     &            LIOGPP   ,LIOGP5   ,LIOCFU   ,LIOXFU   ,LIOHOU   ,
     &            LIOPIN   ,LIOGPUA  ,LCOORD   ,LARPEGEF ,LSMSSIG  ,
     &            LMULC2   ,LSEPPH   ,LFROG    ,LSLAG    ,LRPOLE   ,
     &            LAPRXPK  ,LMLTTH   ,LTWOTL   ,LFPOS    ,LAGHIS   ,
     &            LIOGAUX  ,LOPDIS   ,LVENIN   ,LREGETA  ,LSPRT    ,
     &            LNHDYN   ,LCANARI  ,LOLDPP   ,LADJORO  ,LTRAJ    ,
     &            LTRAJGG  ,LGUESS   ,LCVROSS  ,LOBS     ,LOBSC1   ,
     &            LOBSREF  ,LOBSIO   ,LSIMOB   ,LSIMUL   ,LMDYPP   ,
     &            LELAM    ,LRPLANE  ,LFBDAP   ,LSIDG    ,LCUD     ,
     &            LMESSP   ,LIOSPEC  ,LIOSPBUF ,LBACKG   ,LMINIM   ,
     &            LSCREEN  ,LCOMTIM  ,LREFOUT  ,LIOSSU   ,LIOSCF   ,
     &            LIOSXF   ,LIOSUA   ,LGPOROG  ,LRFRIC   ,LALLOPR  ,
     &            LSITRIC  ,LNOBGON  ,LBLEND   ,LRETC    ,LWRTC    ,
     &            LREFGEN  ,LNEWFFT  ,LCASIG   ,LRUBC    ,LVSLWBC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMFPC   , ONLY : CFPFMT   ,LFPNHPD  ,LFPNHVD

#ifdef DOC

!**** *SUCT0*   - Routine to initialize level 0 control common

!     Purpose.
!     --------
!           Initialize level 0 control commons
!**   Interface.
!     ----------
!        *CALL* *SUCT0(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMCT0
!        COMMON YOMCT0B
!        COMMON YOMARG

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SU0YOMA.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        MODIFIED : 90-06-20 BY D. VASILJEVIC & J. PAILLEUX TO CATER FOR
!                               SIMULATED OBSERVATIONS
!        Modified by W. HECKLEY   : 91-10-10
!        Modified by C.Dreveton   : 92.05.25 (frequency of coupled fields)
!        Modified by R.El Khatib  : 92.09.16 (logical LFBDAP to write some
!                                   diagnostics on trajectory files)
!        Modified by K. YESSAD    : DEC 1992 (adding logicals LVENIN, LREGETA).
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by K. YESSAD    : 08/03/1993 (adding LHDCDIV,LHDCVOR,
!                                   LHDCHV,LHDCSV).
!        R. El Khatib  :93-05-06 Set-up through command line
!        M. Hamrud     :93-07-05 Make use of above for ECMWF
!        Modified by K. YESSAD    : OCTOBER 1993. Semi-implicit scheme with
!                                   not reduced divergence.
!        R. El Khatib  :94-03-02 Full-POS inplementation
!        C. Temperton : 94-05-18 Spectral RT option
!        M.Hamrud      :94-04-08 Upper air gridpoint workfile
!        R. El Khatib  :94-08-30 Memory savings for off-line Full-Pos
!        Ryad El Khatib- 94/11/10 LNHDYN : switch for non-ydrostatic dynamics
!        K. YESSAD (APRIL 1994): unified horizontal diffusion scheme.
!        M. Tolstykh   :31-08-94 CUD interpolation, modified decentering
!                       in semi-Lagrangian scheme
!        L. Isaksen    :95-06-06 LMESSP : distributed memory switch
!        F. Bouttier   :96-02-08 Preset NCONF to imply other defaults
!        Modified : 95-11-16 Ryad El Khatib (Fullpos LFPART2 without arguments)
!        Modified : 95-11-16 Ryad El Khatib (Fullpos : IO switches on 
!                            safe-keeping gridpoint files)
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        F. Veerse     :96.01.22 Command line dependent variational setup
!        C. Temperton  :96-05-17 New semi-implicit solver
!        Modified SEPT 1996 by  K. YESSAD: Spectral transforms for
!                                          transmission coefficients
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering.
!        M. Tolstykh : (OCT 1996) Fourier space horizontal diffusion.
!        C. Temperton  :96-10-23 Two-time-level scheme becomes default
!        G. Radnoti:   (DEC 1996) Spectral blending for ALADIN
!        C. Temperton  :98-01-22 Option to call new FFT992 routine
!        R. El Khatib  :97-06-02 3 NH fields
!        M. Siroka :   97-11-13 : protect LTREC and LWRTC in lam case
!        P. Le Moigne: 97-10-24   setup of LELAM
!     ------------------------------------------------------------------
#endif

      IMPLICIT NONE
      INTEGER KULOUT
      INTEGER J,ICONF
      LOGICAL LL2D
      REAL ZEPS,ZUNIT
#include "namct0.h"

!      ----------------------------------------------------------------
!*       1.    SET DEFAULT VALUES.
!              -------------------

!     1.1 Set implicit default values

      NCONF=1

!     Model
      IF (LFPART2) THEN
        LELAM=(CFPFMT.EQ.'LELAM').OR.(CFPFMT.EQ.'LALON')
        LRPLANE=CFPFMT.EQ.'LELAM'
      ELSE
        IF (NARGS.NE.0) THEN
          LELAM=LUELAM
          IF (LELAM) THEN
            LRPLANE=SIGN(1,INT(UGEMU(10))).EQ.1
          ELSE
            LRPLANE=.FALSE.
          ENDIF
        ELSE
          LELAM  =.FALSE.
          LRPLANE=.FALSE.
        ENDIF
      ENDIF
!     Version and name of experiment 
      IF (.NOT.LFPART2) THEN
        IF (NARGS.NE.0) THEN
          IF(NUECMWF.EQ.1) THEN
            LECMWF=.TRUE.
          ELSEIF (NUECMWF.EQ.2) THEN
            LECMWF=.FALSE.
          ENDIF
          CNMEXP=CUNMEXP
        ELSE
          LECMWF=.TRUE.
          CALL POSNAM(NULNAM,'NAMCT0')
          READ(NULNAM,NAMCT0)
          CNMEXP='0123'
        ENDIF
      ENDIF
!     Quadrature
      IF (NARGS.NE.0.OR.LFPART2) THEN
        NQUAD=NUQUAD
      ELSE
        NQUAD =1
      ENDIF
!     Configuration
      IF (NUCONF.GT.0) THEN
        NCONF=NUCONF
!     else NCONF is the namelist value (default is 1)
      ENDIF

      LL2D=(NCONF/100.EQ.2).OR.(MOD(NCONF,100)/10.EQ.2)
      IF (LL2D.AND.NPROCB.GT.1) THEN
        WRITE (KULOUT,*)
        WRITE (KULOUT,*) ' ABORT IN SUCT0!'
        WRITE (KULOUT,*) '  NPROCB MUST BE 1 FOR 2D-MODEL'
        WRITE (KULOUT,*) '  CONFIGURATIONS'
        CALL ABOR1('SUCT0: ABOR1 CALLED')
      ENDIF
!     Number of time steps
      IF(NUSTOP.GE.0) THEN
        NSTOP=NUSTOP
      ELSE
        NSTOP=2
      ENDIF
!     Advection scheme
      IF((NUSLAG.GT.0).AND.(NCONF.NE.701).AND.(NCONF.NE.926)) THEN
        IF(NUSLAG.EQ.1) THEN
          LSLAG=.FALSE.
          LVENIN=.FALSE.
        ELSEIF(NUSLAG.EQ.3) THEN
          LSLAG=.TRUE.
          LVENIN=.FALSE.
        ELSEIF(NUSLAG.EQ.4) THEN
          LSLAG=.TRUE.
          LVENIN=.TRUE.
        ENDIF
      ELSEIF (NCONF.EQ.923 .AND. .NOT.LELAM) THEN
        LSLAG=.TRUE.
        LVENIN=.FALSE.
      ELSEIF (NCONF.EQ.926) THEN
        LSLAG=.TRUE.
        LVENIN=.FALSE.
      ELSE
        LSLAG=.FALSE.
        LVENIN=.FALSE.
      ENDIF

! Spectral blending for Aladin
      LBLEND=.FALSE.
      NI0=22
      NI1=42

!     Other variables may depend of the previous ones and the command line arg.

      LCRAYPVP =.TRUE.
      LALLOPR  =.FALSE.
      NPRINTLEV= 0
      NFRMASSCON=NSTOP+999999
      NMASSCONS(:)=0

      LIOSPEC =.TRUE.
      LIOSPBUF=.TRUE.
      LIOSSU  =.TRUE.
      LIOSCF  =.TRUE.
      LIOSXF  =.TRUE.
      LIOSUA  =.TRUE.
      LSCREEN =.FALSE.
      LCOMTIM =.FALSE.
      LREFOUT =.FALSE.
      LREFGEN =.FALSE.
      LGPOROG =.FALSE.
      LOLDPP  =.FALSE.
      LOPDIS  =.TRUE.
      LVSLWBC =.FALSE.

      IF (LECMWF) THEN
        LOLDPP  =.TRUE.
        LTWOTL=.TRUE.
        LSPRT =.TRUE.
        LSITRIC=.FALSE.
        LRFRIC=.FALSE.
        LNHDYN=.FALSE.
        LRUBC =.FALSE.
        LOBSC1=.FALSE.
        LOBS  =.FALSE.
        IF(NUCONF.EQ.2) THEN
          LOBSC1=.TRUE.
          NUCONF=1
          NCONF=1
        ENDIF
        LAPRXPK=.TRUE.
        LARPEGEF=.FALSE.
        LMULC2=.FALSE.
        LGRBOP  =.TRUE.
        LFDBOP  =.TRUE.
        IF(NCONF.EQ.1.AND.LOBSC1) THEN
          LOBS=.TRUE.
          NFRHIS=1000
          NHISTS(0)=1
          NHISTS(1)=1
        ENDIF
        IF(NCONF/100.EQ.1) THEN
          LOBS=.TRUE.
        ENDIF
        IF(NCONF.NE.1) THEN
          LOPDIS = .FALSE.
        ENDIF
        IF (NARGS.NE.0.OR.LFPART2) THEN
          IF(NUSMAX.EQ.213) THEN
            NTASKS=11
            LIOLPOL=.TRUE.
            LIOFOU1=.TRUE.
            LIOFOU2=.TRUE.
            LIOTMDT=.TRUE.
            LIODTND=.TRUE.
            LIOGPP =.TRUE.
            LIOGPUA=.TRUE.
          ELSEIF(NUSMAX.EQ.106) THEN
            NTASKS=8
            LIOLPOL=.FALSE.
            LIOFOU1=.TRUE.
            LIOFOU2=.TRUE.
            LIOTMDT=.TRUE.
            LIODTND=.TRUE.
            LIOGPP =.TRUE.
            LIOGPUA=.TRUE.
          ELSEIF(NUSMAX.EQ.63) THEN
            NTASKS=8
            LIOLPOL=.FALSE.
            LIOFOU1=.TRUE.
            LIOFOU2=.TRUE.
            LIOTMDT=.TRUE.
            LIODTND=.TRUE.
            LIOGPP =.TRUE.
            LIOGPUA=.TRUE.
          ELSE
            NTASKS=4
            LIOLPOL=.FALSE.
            LIOFOU1=.FALSE.
            LIOFOU2=.FALSE.
            LIOTMDT=.FALSE.
            LIODTND=.FALSE.
            LIOGPP =.FALSE.
            LIOGPUA=.FALSE.
          ENDIF
        ELSE
          NTASKS=4
          LIOLPOL=.FALSE.
          LIOFOU1=.FALSE.
          LIOFOU2=.FALSE.
          LIOTMDT=.FALSE.
          LIODTND=.FALSE.
          LIOGPP =.FALSE.
          LIOGPUA=.FALSE.
        ENDIF
        LSIMUL=.FALSE.
        LSMSSIG =.FALSE.
        LRPOLE=.FALSE.
        LMLTSK=.TRUE.
        LFBDAP=.FALSE.
        LCOORD=.FALSE.
        LNF   =.TRUE.
        LNOR  =.FALSE.
        LMPLOT=.FALSE.
        NFRPLT=1
        NTRALO=0
        NFFTCR=1
        CFPATH='ICMSH'
        CFCLASS='rd'
        IF (ABS(NCONF)/100.EQ.8) THEN
          CTYPE='sg'
        ELSE
          CTYPE='fc'
        ENDIF
        CNPPATH=' '
        CNDISPP=' '
        CFDIRLST=' '
        LIOFOU15=.FALSE.
        LIOGP5=.FALSE.
        LIOCFU=.FALSE.
        LIOXFU=.FALSE.
        LIOHOU=.TRUE.
        LIOPIN=.TRUE.
        LSEPPH=.FALSE.
        LFROG =.TRUE.
        LMDYPP = .FALSE.
        NSTART=0
        NTSPL =1
        N2DINI=1
        N3DINI=0
        NSPPR =0
        NFRPOS=NSTOP
        NFRISP=1
        NFRHIS=NSTOP
        NFRCO =0
        NFRGDI=1
        NFRSDI=24
        NFRDHFG=4
        NFRDHFZ=4
        NFRDHFD=4
        NFRDHP=48
        DO J=0,JPNPST
          NPOSTS(J)=0
          NPISPS(J)=0
          NHISTS(J)=0
          NGDITS(J)=0
          NSDITS(J)=0
          NDHFGTS(J)=0
          NDHFZTS(J)=0
          NDHFDTS(J)=0
          NDHPTS(J)=0
        ENDDO
        NPISPS(0)=1
        NPISPS(1)=100000
        LCANARI=.FALSE.
        LNOBGON=.FALSE.
        LGUESS=.TRUE.
        IF(NCONF/100.EQ.1)THEN
          LBACKG=.TRUE.
        ELSE
          LBACKG=.FALSE.
        ENDIF
        IF ((NCONF/100.EQ.1).OR.(NCONF/100.EQ.8)
     &   .OR.(NCONF.EQ.923))THEN
          LMINIM=.TRUE.
        ELSE
          LMINIM=.FALSE.
        ENDIF
        LCVROSS = .FALSE.
        LOBSREF=.FALSE.
        LSIMOB=.FALSE.
        LOBSIO=.FALSE.
        LADJORO=.FALSE.
        LTRAJ=.FALSE.
        LTRAJGG=.FALSE.
        NCNTVAR = 2
        LMLTTH=.FALSE.
        LREGETA=.FALSE.
        NOPGMR=0
        LSIDG=.FALSE.
        LFPOS=.FALSE.
        LAGHIS=.FALSE.
        LIOGAUX=.TRUE.
        CFPNCF='ncf927'
        LNEWFFT=.TRUE.
      ELSE
        IF(NUCONF.EQ.2) THEN
          LOBSC1=.TRUE.
          NUCONF=1
          NCONF=1
          LOBS=.TRUE.
          NFRHIS=1000
          NHISTS(0)=1
          NHISTS(1)=1
        ELSE
          LOBSC1=.FALSE.
          LOBS=.FALSE.
        ENDIF
        LTWOTL=.TRUE.
        LSPRT =.FALSE.
        LSITRIC=.FALSE.
        LRFRIC=.FALSE.
        LNHDYN=.FALSE.
        LRUBC =.FALSE.
        LARPEGEF=.TRUE.
        LAPRXPK=.FALSE.
        LFBDAP=.TRUE.
        LMULC2=.FALSE.
        NFFTCR=1
        IF (NCONF.EQ.1.AND.(NARGS.NE.0.OR.LFPART2)) THEN
          LMLTSK=.TRUE.
        ELSE
          LMLTSK=.FALSE.
        ENDIF
        IF (NARGS.NE.0.OR.LFPART2) THEN
          IF (NCONF.EQ.1) THEN
            NFRHIS=1
            NHISTS(0)=-10
            NHISTS(1)=-0
            NHISTS(2)=-6
            NHISTS(3)=-12
            NHISTS(4)=-18
            NHISTS(5)=-24
            NHISTS(6)=-30
            NHISTS(7)=-36
            NHISTS(8)=-48
            NHISTS(9)=-60
            NHISTS(10)=-72
            NFRPOS=1
            NPOSTS(0)=-10
            NPOSTS(1)=-0
            NPOSTS(2)=-6
            NPOSTS(3)=-12
            NPOSTS(4)=-18
            NPOSTS(5)=-24
            NPOSTS(6)=-30
            NPOSTS(7)=-36
            NPOSTS(8)=-48
            NPOSTS(9)=-60
            NPOSTS(10)=-72
            NFRSDI=20
            NFRISP=1
            DO J=11,JPNPST
              NPOSTS(J)=0
              NHISTS(J)=0
            ENDDO
            DO J=0,JPNPST
              NGDITS(J)=0
              NSDITS(J)=0
              NDHFGTS(J)=0
              NDHFZTS(J)=0
              NDHFDTS(J)=0
              NDHPTS(J)=0
              NPISPS(J)=0
            ENDDO
            NPISPS(0)=1
            NPISPS(1)=100000
          ELSEIF (NCONF.EQ.701) THEN
            NFRHIS=1
            NFRPOS=4
            NFRISP=1
            NFRSDI=1
            NHISTS(0)=-1
            NHISTS(1)=-0
            DO J=0,JPNPST
              NPOSTS(J)=0
              NPISPS(J)=0
              NGDITS(J)=0
              NSDITS(J)=0
              NDHFGTS(J)=0
              NDHFZTS(J)=0
              NDHFDTS(J)=0
              NDHPTS(J)=0
            ENDDO
            NPISPS(0)=1
            NPISPS(1)=100000
            DO J=2,JPNPST
              NHISTS(J)=0
            ENDDO
          ELSEIF (NCONF.EQ.101 .OR. NCONF.EQ.131
     &     .OR. NCONF.EQ.151 .OR. NCONF.EQ.351) THEN
            NFRHIS=1 
            NFRPOS=4
            NFRSDI=1
            NFRISP=1
            DO J=0,JPNPST
              NPOSTS(J)=0
              NHISTS(J)=0
              NGDITS(J)=0
              NPISPS(J)=0
              NSDITS(J)=0
              NDHFGTS(J)=0
              NDHFZTS(J)=0
              NDHFDTS(J)=0
              NDHPTS(J)=0
            ENDDO
          ENDIF
        ELSE
          NFRHIS=1
          NFRPOS=4
          NFRISP=1
          NFRSDI=1
          DO J=0,JPNPST
            NPOSTS(J)=0
            NPISPS(J)=0
            NHISTS(J)=0
            NGDITS(J)=0
            NSDITS(J)=0
            NDHFGTS(J)=0
            NDHFZTS(J)=0
            NDHFDTS(J)=0
            NDHPTS(J)=0
          ENDDO
          NPISPS(0)=1
          NPISPS(1)=100000 
        ENDIF
        IF (NCONF.EQ.1) THEN
          IF (LSLAG) THEN
            LREGETA=.TRUE.
          ELSE
            LREGETA=.FALSE.
          ENDIF
        ELSE
          LREGETA=.FALSE.
        ENDIF
        IF (NCONF.EQ.1) THEN
          IF (LSLAG.AND..NOT.LELAM) THEN
            LRPOLE=.TRUE.
          ELSE
            LRPOLE=.FALSE.
          ENDIF
        ELSEIF (NCONF.EQ.923 .AND. .NOT.LELAM) THEN
          LRPOLE=.TRUE.
        ELSEIF (NCONF.EQ.926) THEN
          LRPOLE=.TRUE.
        ELSE
          LRPOLE=.FALSE.
        ENDIF
        IF (NCONF.EQ.1) THEN
          IF (NARGS.NE.0) THEN
            ZEPS=1.E-12
            IF (ABS(USTRET-1.).GT.ZEPS) THEN
              NOPGMR =2
              LSIDG  =.TRUE.
            ELSE
              NOPGMR =0
              LSIDG  =.FALSE.
            ENDIF
          ELSE
            NOPGMR =0
            LSIDG  =.FALSE.
          ENDIF
        ELSE
          NOPGMR =0
          LSIDG  =.FALSE.
        ENDIF
        IF (NCONF.EQ.701) THEN
          LCANARI=.TRUE.
          LSIMOB=.FALSE.
          LOBS=.TRUE.
        ELSE
          LCANARI=.FALSE.
          LSIMOB=.TRUE.
          LOBS=.FALSE.
        ENDIF
        LCUD=.FALSE.
        LSIMUL=.FALSE.
        LSMSSIG =.FALSE.
        NTASKS=4
        LFDBOP=.FALSE.
        LGRBOP=.FALSE.
        LNF   =.TRUE.
        LNOR  =.FALSE.
        LMPLOT=.FALSE.
        NFRPLT=1
        NTRALO=0
        NCYCLE=0
        CFPATH='ICMSH'
        CFCLASS='rd'
        IF (ABS(NCONF)/100.EQ.8) THEN
          CTYPE='sg'
        ELSE
          CTYPE='fc'
        ENDIF
        CNPPATH=' '
        CNDISPP=' '
        CFDIRLST=' '
        LIOLPOL=.FALSE.
        LIOFOU1=.FALSE.
        LIOFOU15=.FALSE.
        LIOFOU2=.FALSE.
        LIOTMDT=.FALSE.
        LIODTND=.FALSE.
        LIOGPUA=.FALSE.
        LIOGPP=.FALSE.
        LIOGP5=.FALSE.
        LIOCFU=.FALSE.
        LIOXFU=.FALSE.
        LIOHOU=.TRUE.
        LIOPIN=.TRUE.
        LSEPPH=.FALSE.
        LFROG =.TRUE.
        LMDYPP = .FALSE.
        NSTART=0
        NTSPL =1
        N2DINI=1
        N3DINI=0
        NSPPR =0
        NFRCO =0
        NFRGDI=1
        NFRDHFG=4
        NFRDHFZ=4
        NFRDHFD=4
        NFRDHP=48
        LGUESS=.TRUE.
        IF(NCONF/100.EQ.1)THEN
          LBACKG=.TRUE.
        ELSE
          LBACKG=.FALSE.
        ENDIF
        IF ((NCONF/100.EQ.1).OR.(NCONF/100.EQ.8)
     &   .OR.(NCONF.EQ.923))THEN
          LMINIM=.TRUE.
        ELSE
          LMINIM=.FALSE.
        ENDIF
        LCVROSS = .FALSE.
        LOBSREF=.FALSE.
        LOBSIO=.FALSE.
        LADJORO=.FALSE.
        LTRAJ=.FALSE.
        LTRAJGG=.FALSE.
        NCNTVAR = 2
        LMLTTH=.FALSE.
        LCOORD=.FALSE.
        LFPOS=.FALSE.
        LAGHIS=.FALSE.
        LIOGAUX=.FALSE.
        CFPNCF='ncf927'
        LNEWFFT=.FALSE.
      ENDIF

      LRETC=.FALSE.
      LWRTC=.FALSE.
      LCASIG=.FALSE.

!      ----------------------------------------------------------------
!*       2.    Modifies default values.
!              -----------------------

!        2.1   Read namelist

      CALL POSNAM(NULNAM,'NAMCT0')
      READ(NULNAM,NAMCT0)

!        2.2   Overwrite namelist with command line arguments

      IF (NUCONF.GT.0) THEN
        IF (NCONF.NE.NUCONF) THEN
          NCONF=NUCONF
          WRITE(NULOUT,*) 'NCONF   OVERWRITTEN BY COMAND LINE'
        ENDIF
      ENDIF
      IF (NARGS.NE.0) THEN
        IF (LUELAM.AND..NOT.LELAM) THEN
          LELAM=LUELAM
          WRITE(NULOUT,*) 'LELAM OVERWRITTEN BY COMAND LINE'
        ENDIF 
        IF (LELAM) THEN
          IF(LRPLANE.AND.SIGN(1,INT(UGEMU(10))).NE.1) THEN
            LRPLANE=.FALSE.
            WRITE(NULOUT,*) 'LRPLANE OVERWRITTEN BY COMAND LINE'
          ENDIF
        ENDIF
        IF((NUECMWF.EQ.1).AND.(.NOT.LECMWF)) THEN
          LECMWF=.TRUE.
          WRITE(NULOUT,*) 'LECMWF  OVERWRITTEN BY COMAND LINE'
        ELSEIF((NUECMWF.EQ.2).AND.(LECMWF)) THEN
          LECMWF=.FALSE.
          WRITE(NULOUT,*) 'LECMWF  OVERWRITTEN BY COMAND LINE'
        ENDIF
        IF (.NOT.LELAM.AND.NQUAD.NE.NUQUAD) THEN
          NQUAD=NUQUAD
          WRITE(NULOUT,*) 'NQUAD   OVERWRITTEN BY COMAND LINE'
        ENDIF
        IF (NCONF.EQ.926) THEN
          IF (CNMEXP.EQ.CUNMEXP) THEN
            WRITE(NULERR,*) 'WARNING !! YOU ARE DOING IDENTITY'
            CALL ABOR1('SUCT0: ABOR1 CALLED')
          ENDIF
        ELSE
          IF (CNMEXP.NE.CUNMEXP) THEN
            CNMEXP=CUNMEXP
            WRITE(NULOUT,*) 'CNMEXP  OVERWRITTEN BY COMAND LINE'
          ENDIF
        ENDIF
      ENDIF
      IF(NUSTOP.GE.0) THEN
        IF (NSTOP.NE.NUSTOP) THEN
          NSTOP=NUSTOP
          WRITE(NULOUT,*) 'NSTOP   OVERWRITTEN BY COMAND LINE'
        ENDIF
      ENDIF
      IF(NUSLAG.GT.0) THEN
        IF((NUSLAG.EQ.1).AND.(LSLAG)) THEN
          LSLAG=.FALSE.
          WRITE(NULOUT,*) 'LSLAG   OVERWRITTEN BY COMAND LINE'
        ELSEIF((NUSLAG.GE.3).AND.(.NOT.LSLAG)) THEN
          LSLAG=.TRUE.
          WRITE(NULOUT,*) 'LSLAG   OVERWRITTEN BY COMAND LINE'
        ELSE
          IF((NUSLAG.EQ.3).AND.(LVENIN)) THEN
            LVENIN=.FALSE.
            WRITE(NULOUT,*) 'LVENIN  OVERWRITTEN BY COMAND LINE'
          ELSEIF((NUSLAG.EQ.4).AND.(.NOT.LVENIN)) THEN
            LVENIN=.TRUE.
            WRITE(NULOUT,*) 'LVENIN  OVERWRITTEN BY COMAND LINE'
          ENDIF
        ENDIF
      ENDIF

!        2.3   Reset values and test

      IF (.NOT.LECMWF.AND..NOT.LFPOS) THEN
        CNPPATH=' '
      ENDIF
      ZUNIT=3600.
      IF ((UTSTEP.GT.0.).AND.(NFRPOS.LT.0)) THEN
        NFRPOS=NINT((REAL(-NFRPOS)*ZUNIT)/UTSTEP)
      ENDIF
      IF ((UTSTEP.GT.0.).AND.(NFRISP.LT.0)) THEN
        NFRISP=NINT((REAL(-NFRISP)*ZUNIT)/UTSTEP)
      ENDIF
      IF ((UTSTEP.GT.0.).AND.(NFRHIS.LT.0)) THEN
        NFRHIS=NINT((REAL(-NFRHIS)*ZUNIT)/UTSTEP)
      ENDIF
      IF ((UTSTEP.GT.0.).AND.(NFRSDI.LT.0)) THEN
        NFRSDI=NINT((REAL(-NFRSDI)*ZUNIT)/UTSTEP)
      ENDIF
      IF(LFROG)THEN
        NTSPL=1
      ELSE
        NTSPL=2
      ENDIF
      ICONF=NCONF/100
      IF(ICONF.EQ.9.OR.LFPART2) THEN
        NOPGMR =0
        LSIDG  =.FALSE.
      ENDIF
      IF ( .NOT.LMLTSK ) NTASKS = 1
      NDISPL=1
      NTRALO=0

      IF (LFPART2) THEN
        LSLAG=.FALSE.
        LFPOS=.TRUE.
        CTYPE='an'
        IF (LFPNHPD.AND.LFPNHVD) THEN
          LNHDYN=.TRUE.
        ELSEIF (LFPNHPD.OR.LFPNHVD) THEN
          IF (LFPNHPD) THEN
            WRITE (KULOUT,*) 'VERTICAL DIVERGENCE MISSING IN REQUEST'
          ELSE
            WRITE (KULOUT,*) 'PRESSURE DEPARTURE MISSING IN REQUEST'
          ENDIF
          CALL ABOR1('SUCT0: ABOR1 CALLED')
        ENDIF
      ENDIF
      IF ( NCONF.NE.101 .AND. NCONF.NE.131 .AND. NCONF.NE.151
     &                                     .AND. NCONF.NE.701 ) THEN
        LSIMOB=.TRUE.
      ENDIF

      IF (NCONF.NE.1) LOBSC1=.FALSE.
      IF (LOBSC1) LSIMOB=.FALSE.
      IF (LSIMOB) NCNTVAR=1
      IF (NPRINTLEV.GT.0) LOPDIS = .TRUE.

      IF (NCONF.EQ.131) THEN
        LOBSREF = .TRUE.
      ELSE
        LOBSREF = .FALSE.
      ENDIF

      IF (NCONF.NE.1.OR..NOT.LOBSC1) THEN
        LADJORO=.FALSE.
      ENDIF

      IF(LSLAG.AND.
     &   (NCONF.EQ.122.OR.NCONF.EQ.202.OR.NCONF.EQ.322.OR.
     &    NCONF.EQ.422.OR.NCONF.EQ.522.OR.NCONF.EQ.622.OR.
     &    NCONF.EQ.123.OR.NCONF.EQ.203.OR.NCONF.EQ.323.OR.
     &    NCONF.EQ.423.OR.NCONF.EQ.523.OR.NCONF.EQ.623)) THEN
        WRITE (KULOUT,*)
     &   'SEMI-LAGRANGIAN NOT CODED FOR THIS CONFIGURATION!'
        CALL ABOR1('SUCT0: ABOR1 CALLED')
      ENDIF

      IF ( LMDYPP .AND. NCONF.NE.1 ) THEN
        WRITE (KULOUT,*) ' '
        WRITE (KULOUT,*) ' MODERN DYNAMICAL MET POST-PROCESSING ',
     &   ' SHOULD NOT BE USE IN OTHER CONFIGURATIONS THAN 1 '
        WRITE (KULOUT,*) ' it is now reset to false '
        WRITE (KULOUT,*) ' '
        LMDYPP = .FALSE.
      ENDIF

      IF (LFDBOP) THEN
        LGRBOP=.TRUE.
      ENDIF

      IF (.NOT.LSLAG) THEN
        LCUD=.FALSE.
        LTWOTL=.FALSE.
      ENDIF

      IF (NCONF.EQ.701) LRPOLE=.FALSE.

      IF (NCONF.EQ.923 .AND. .NOT.(LSLAG.AND.LRPOLE) .AND. .NOT.LELAM)
     &   WRITE(KULOUT,*) ' CAUTION : CONF. 923 WITHOUT POLE POINTS !' 

      IF (NOPGMR.NE.0.AND.NOPGMR.NE.2.AND.NOPGMR.NE.4) THEN
        WRITE (KULOUT,*)
        WRITE (KULOUT,*) ' ABORT IN SUCT0!'
        WRITE (KULOUT,*) '  UNAUTHORISED VALUE OF NOPGMR.'
        WRITE (KULOUT,*) '  AUTHORISED VALUES OF NOPGMR: 0, 2 OR 4.'
        CALL ABOR1('SUCT0: ABOR1 CALLED')
      ENDIF

      IF (LELAM) THEN
        NOPGMR =0
        LSIDG  =.FALSE.
      ENDIF

      IF ((LELAM.OR.LRPLANE).AND.LCUD) THEN
        WRITE (KULOUT,*) 'SUCT0: CUD-5 interpolations not yet coded '
     &   ,'for plane geometry.'
        CALL ABOR1('SUCT0: ABOR1 CALLED')
      ENDIF

      IF ((LELAM.OR.LRPLANE).AND.(LRETC.OR.LWRTC)) THEN
        WRITE (KULOUT,*) 'SUCT0: transform of radiation
     &    coefficients not yet coded for plane geometry.'
        CALL ABOR1('SUCT0: ABOR1 CALLED')
      ENDIF

      IF (LMESSP) THEN
        LCRAYPVP=.FALSE.
      ENDIF
      IF(.NOT.LCRAYPVP) THEN
        LMLTSK  = .FALSE.
        NTASKS  = 1
        LMULC2  = .FALSE.
        LIOLPOL = .FALSE.
        LIOFOU1 = .FALSE.
        LIOFOU2 = .FALSE.
        LIOTMDT = .FALSE.
        LIODTND = .FALSE.
        LIOGPP  = .FALSE.
        LIOGPUA = .FALSE.
        LIOSPEC = .FALSE.
        LIOSPBUF= .FALSE.
        LIOSSU  = .FALSE.
        LIOSCF  = .FALSE.
        LIOSXF  = .FALSE.
        LIOSUA  = .FALSE.
        LMLTTH  = .FALSE.
        LIOPIN  = .FALSE.
        LIOHOU  = .FALSE.
        LIOGAUX = .FALSE.
      ENDIF   

      IF (LRETC.AND.LWRTC) THEN
        CALL ABOR1('SUCT0: LRETC AND LWRTC cannot be both to TRUE.')
      ENDIF
      IF (LRETC.OR.LWRTC) THEN
        IF (LRPOLE) THEN
          WRITE (NULERR,*) 'SUCT0: LRETC OR LWRTC ',
     &     'can be used only without points at the poles.'
          CALL ABOR1('SUCT0: ABOR1 CALLED')
        ENDIF
        IF (LMESSP) THEN
          WRITE (NULERR,*) 'SUCT0: LRETC OR LWRTC ',
     &     'cannot yet be used with distributed memory.'
          CALL ABOR1('SUCT0: ABOR1 CALLED')
        ENDIF
        IF (LELAM) THEN
          WRITE (NULERR,*) 'SUCT0: LRETC OR LWRTC ',
     &     'cannot yet be used with plane geometry.'
          CALL ABOR1('SUCT0: ABOR1 CALLED')
        ENDIF
      ENDIF
      IF (LVSLWBC.AND.(.NOT.LNHDYN)) THEN
          WRITE (KULOUT,*) 'SUCT0: LVSLWBC is done only ',
     &     'for Non-hydrostatic model'
          CALL ABOR1('SUCT0: ABOR1 CALLED')
      ENDIF
      IF (LVSLWBC.AND.LTWOTL) THEN
          WRITE (KULOUT,*) 'SUCT0: LVSLWBC is done only ',
     &     'for 3TL.'
          CALL ABOR1('SUCT0: ABOR1 CALLED')
      ENDIF
      IF (LVSLWBC.AND..NOT.(LSLAG)) THEN
          WRITE (KULOUT,*) 'SUCT0: LVSLWBC is done only ',
     &     'for SL mode.'
          CALL ABOR1('SUCT0: ABOR1 CALLED')
      ENDIF
!      -----------------------------------------------------------
!*       3.    Print final values.
!              ------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMCT0B '')')
      WRITE(UNIT=KULOUT,FMT='('' LECMWF = '',L2)') LECMWF
      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMCT0 '')')
      WRITE(UNIT=KULOUT,FMT='('' LMLTSK = '',L2,'' LCRAYPVP = '',L2 
     &     ,'' LNF    = '',L2,'' LFDBOP = '',L2,'' LGRBOP = '',L2
     &     ,'' LFBDAP = '',L2,'' LCOORD = '',L2,'' LMPLOT = '',L2)')
     & LMLTSK,LCRAYPVP,LNF,LFDBOP,LGRBOP,LFBDAP,LCOORD,LMPLOT
      WRITE(UNIT=KULOUT,FMT='('' LMESSP = '',L2)') LMESSP
      WRITE(UNIT=KULOUT,FMT='('' NFRPLT = '',I6,'' NCONF  = '',I6
     &     ,'' NTASKS = '',I6,'' NCYCLE = '',I6
     &     ,'' NFFTCR = '',I6,'' NTRALO = '',I6)')
     & NFRPLT,NCONF ,NTASKS,NCYCLE,NFFTCR,NTRALO
      WRITE(UNIT=KULOUT,FMT='('' CNMEXP = '',A16)')CNMEXP
      WRITE(UNIT=KULOUT,FMT='('' CFPATH  = '',A200)') CFPATH
      WRITE(UNIT=KULOUT,FMT='('' LSEPPH = '',L2,'' LFROG = '',L2
     &     ,'' LSLAG = '',L2,'' LRPOLE = '',L2,'' LMULC2 = '',L2)')
     & LSEPPH,LFROG ,LSLAG,LRPOLE,LMULC2
      WRITE(UNIT=KULOUT,FMT='('' LCUD = '',L2,'' LRUBC = '',L2)') 
     &      LCUD,LRUBC
      WRITE(UNIT=KULOUT,FMT='('' LVSLWBC = '',L2)') LVSLWBC
      WRITE(UNIT=KULOUT,FMT='('' LSPRT = '',L2,'' LNHDYN = '',L2
     &     ,'' LTWOTL = '',L2,'' LRFRIC = '',L2)')
     &      LSPRT,LNHDYN,LTWOTL,LRFRIC
      WRITE(UNIT=KULOUT,FMT='('' LSITRIC = '',L2)') LSITRIC
      WRITE(UNIT=KULOUT,FMT='('' LNEWFFT = '',L2)') LNEWFFT
      IF(LAPRXPK) THEN
        WRITE(UNIT=KULOUT,FMT='(A)') ' LAPRXPK=.TRUE. :'
     &   // ' FULL LEVEL PRESSURES WILL BE CALCULATED ACCORDING TO'
        WRITE(UNIT=KULOUT,FMT='(A)')
     &   ' THE APPROXIMATE (CHEAPER) DEFINITION:'
     &   // ' PK=(PK+1/2 + PK-1/2) * 0.5   (IN GPPRE)'
      ELSE
        WRITE(UNIT=KULOUT,FMT='(A)') ' LAPRXPK=.FALSE. :'
     &   //' ACCURATE DEFINITION OF FULL LEVELS USED (IN GPPRE)'
      ENDIF
      WRITE(UNIT=KULOUT,FMT='('' LMDYPP = '',L2)')
     & LMDYPP
      WRITE(UNIT=KULOUT,FMT='('' NQUAD  = '',I6,'' N2DINI = '',I6
     &     ,'' NSPPR  = '',I6)')
     & NQUAD,N2DINI,NSPPR
      WRITE(UNIT=KULOUT,FMT='('' NSTART = '',I6,'' NSTOP  = '',I6
     &     ,'' NTSPL  = '',I6,'' NFRPOS = '',I6,'' NFRISP = '',I6
     &     ,'' NFRHIS = '',I6,'' NFRGDI = '',I6,'' NFRSDI = '',I6)')
     & NSTART,NSTOP ,NTSPL ,NFRPOS,NFRISP,NFRHIS,NFRGDI,NFRSDI
      WRITE(UNIT=KULOUT,FMT='('' NFRDHFG = '',I6,'' NFRDHFZ = '',I6,
     &'' NFRDHFD = '',I6,'' NFRDHP = '',I6)')
     & NFRDHFG,NFRDHFZ,NFRDHFD,NFRDHP
      WRITE(UNIT=KULOUT,FMT='('' NFRCO = '',I6)') NFRCO

      WRITE(KULOUT,*) ' NPOSTS =  '
     & ,NPOSTS(0),(NPOSTS(J),J=1,ABS(NPOSTS(0)))
      WRITE(KULOUT,*) ' NPISPS =  '
     & ,NPISPS(0),(NPISPS(J),J=1,ABS(NPISPS(0)))
      WRITE(KULOUT,*) ' NHISTS =  '
     & ,NHISTS(0),(NHISTS(J),J=1,ABS(NHISTS(0)))
      WRITE(KULOUT,*) ' NGDITS =  '
     & ,NGDITS(0),(NGDITS(J),J=1,ABS(NGDITS(0)))
      WRITE(KULOUT,*) ' NSDITS =  '
     & ,NSDITS(0),(NSDITS(J),J=1,ABS(NSDITS(0)))
      WRITE(KULOUT,*) ' NDHPTS =  '
     & ,NDHPTS(0),(NDHPTS(J),J=1,ABS(NDHPTS(0)))
      WRITE(KULOUT,*) ' NDHFGTS = '
     & ,NDHFGTS(0),(NDHFGTS(J),J=1,ABS(NDHFGTS(0)))
      WRITE(KULOUT,*) ' NDHFZTS = '
     & ,NDHFZTS(0),(NDHFZTS(J),J=1,ABS(NDHFZTS(0)))
      WRITE(KULOUT,*) ' NDHFDTS = '
     & ,NDHFDTS(0),(NDHFDTS(J),J=1,ABS(NDHFDTS(0)))
      WRITE(KULOUT,*) ' NMASSCONS = '
     & ,NMASSCONS(0),(NMASSCONS(J),J=1,ABS(NMASSCONS(0)))

      WRITE(UNIT=KULOUT,FMT='('' LCANARI= '',L2,'' LCASIG= '',L2
     &     ,'' LGUESS = '',L2,'' LOBSC1 = '',L2
     &     ,'' LOBSREF= '',L2,'' LOBS = '',L2
     &     ,'' LOBSIO = '',L2,'' LSIMOB = '',L2
     &     ,'' LADJORO= '',L2,'' LTRAJ = '',L2,'' LTRAJGG  = '',L2)')
     & LCANARI,LCASIG,LGUESS,LOBSC1,LOBSREF,LOBS,LOBSIO,LSIMOB
     &,LADJORO,LTRAJ,LTRAJGG
      WRITE(UNIT=KULOUT,FMT='('' LSCREEN = '',L2,'' LBACKG = '',L2
     &     ,'' LMINIM = '',L2)') LSCREEN,LBACKG,LMINIM
      WRITE(UNIT=KULOUT,FMT='('' NPRINTLEV  = '',I2)') NPRINTLEV
      WRITE(UNIT=KULOUT
     &  ,FMT='('' LELAM  = '',L2,'' LRPLANE  = '',L2)') LELAM,LRPLANE
      WRITE(UNIT=KULOUT
     &  ,FMT='('' LVENIN = '',L2,'' LREGETA = '',L2)')
     &   LVENIN,LREGETA
      WRITE(UNIT=KULOUT,FMT='('' NOPGMR  = '',I2)') NOPGMR
      WRITE(UNIT=KULOUT,FMT='('' LSIDG = '',L2)') LSIDG
      WRITE(UNIT=KULOUT,FMT='('' LARPEGEF = '',L2)') LARPEGEF
      WRITE(UNIT=KULOUT,FMT='('' LFPOS = '',L2,'' LAGHIS = '',L2,
     & '' LIOGAUX = '',L2)') LFPOS, LAGHIS, LIOGAUX
      WRITE(UNIT=KULOUT,FMT='('' CFPNCF = '',A6,'' LFPART2 = '',L2)')
     & CFPNCF, LFPART2
      WRITE(UNIT=KULOUT,FMT='('' LOLDPP ='',L2,'' LGPOROG='',L2)')
     & LOLDPP,LGPOROG

      IF (NCONF/100.EQ.1.OR.NCONF.EQ.801) THEN
        IF (NCNTVAR.EQ.1) THEN
          WRITE(NULOUT,'('' NCNTVAR = 1: CONTROL VARIABLES ARE'',
     &     '' MODEL VARIABLES'')')
        ELSEIF (NCNTVAR.EQ.2) THEN
          WRITE(NULOUT,'('' NCNTVAR = 2: CONTROL VARIABLES ARE'',
     &     '' DEPARTURES FROM THE FIRST GUESS '',/,
     &     '' NORMALIZED BY FORECAST ERROR '',
     &     '' STANDARD DEVIATIONS'',/,
     &     '' PROJECTED ONTO THE EIGENVALUES OF THE '',
     &     '' VERTICAL PREDICTION ERROR CORRELATION'',
     &     '' MATRICES'')')
        ELSE
          WRITE(NULOUT,'('' NCNTVAR = '',I5)') NCNTVAR
        ENDIF
        IF (LCVROSS) THEN
          WRITE(NULOUT,
     &     '('' NOTE: GRADIENT CONTRIBUTION WILL BE RESTRICTED''
     &         ,'' TO THAT OF ROSSBY MODES'')')
        ENDIF
      ENDIF
      WRITE(UNIT=KULOUT,FMT='(A,L2,A,L2)')
     & ' LRETC = ',LRETC,' ; LWRTC = ',LWRTC
      IF (LELAM) THEN
        WRITE(UNIT=KULOUT,
     &   FMT='(''LBLEND ='',L2)') LBLEND 
        IF (LBLEND) THEN 
          WRITE(UNIT=KULOUT,FMT='('' NI0  = '',I2)') NI0  
          WRITE(UNIT=KULOUT,FMT='('' NI1  = '',I2)') NI1
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUCT0
