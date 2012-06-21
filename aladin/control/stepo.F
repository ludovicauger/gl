      SUBROUTINE STEPO(CDCONF)


      USE PARDIM   , ONLY : JPMXLE
      USE YOMDIM   , ONLY : NDGL     ,NFGPUA   ,NFLSUR   ,NSPEC2   ,
     &            NSAUX    ,NFPSPA   ,NFPSPD   ,NFPSPB   ,NFPDYNB  ,
     &            NFLEVL
      USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
      USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,LALLOPR  ,
     &            LCRAYPVP ,LFPOS    ,LOPDIS   ,LCANARI  ,LOBS     ,
     &            LOBSC1   ,LOBSREF  ,LOBSIO   ,LMESSP   ,LELAM    ,
     &            LNHDYN   ,LRUBC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMMUL   , ONLY : M
      USE YOMLDDH  , ONLY : LSDDH    ,LHDVRF   ,LHDOUFG  ,LHDOUFZ  ,
     &            LHDOUFD  ,LHDOUP
      USE YOMECTAB , ONLY : NTSLPT   ,NTSLOTNO
      USE YOMCUN   , ONLY : CMAFILES
      USE YOMSP    , ONLY : SPA3     ,SPAUX
      USE YOMFPC   , ONLY : CFPFMT
      USE YOMFP4   , ONLY : NDYNFPB
      USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF
      USE YOMAFPB  , ONLY : NLENAFPBL,AFPBUF
      USE YOMFPSP  , ONLY : SPAFP    ,SPBFP    ,SPDFP
      USE YOMAUXB  , ONLY : NLENAUXB ,GAUXBUF
      USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
      USE YOMMPAUX , ONLY : TIMARI
      USE YOMTEND  , ONLY : NTNDPNT
      USE YOMDYN   , ONLY : NSITER
      USE YEMSP    , ONLY : SPA1     ,SPUB     ,SPVB

#ifdef DOC

!**** *STEPO*  - Controls integration job at lowest level

!     Purpose.
!     --------
!        CONTROLS THE INTEGRATION

!**   Interface.
!     ----------
!        *CALL* *STEPO(CDCONF)

!        Explicit arguments :
!        --------------------
!     CHARACTER*9 CDCONF
!   1 : configuration of IOPACK     IO handling
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform (under SCAN2M*)
!   4 : configuration of CPG        grid point computations   (under SCAN2M*)
!   5 : configuration of POS        post processing           (under SCAN2M*)
!   6 : configuration of OBS        comparison to observations(under SCAN2M*)
!   7 : configuration of FTDIR      direct Fourier transform  (under SCAN2M*)
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    IOPACK   - IO handling
!     ----------    LTINVH   - inverse Legendre transform
!                   OBSM     - comparison to observations
!                   LTDIRH   - direct Legendre transform
!                   SPCH     - spectral space computations.
!                   MIOBUFR  - MIO IO package routine
!                   MIOSREC  - MIO IO package routine
!                   MIOCREC  - MIO IO package routine
!                   MIOPRTAB - MIO IO package routine
!                   SCAN2H   - interface for IO scan 2
!                   SUALSPA  - allocate spectral array
!                   WRSPEC   - write out spectral arrays
!                   USER_CLOCK-timing

!        Called by CNT4 and:
!                   CACUMTND.
!                   CADAVR,CAHUCX,CAN1,CAPSCX,CAVTCX.
!                   CMACAD.
!                   CNT4AD,CNT4TL.
!                   COSJC,COSJG,COVOPOB.
!                   CVAR2,CVAR2AD,CVAR2IN,CVAR2INAD,CVARBL,CVARBLAD.
!                   EDFI3.
!                   NMDIAG,NMIJC,NNMI2AD,NNMI2TL,NNMI3,NNMI3AD,NNMI3TL.
!                   OBSIO3D.
!                   SCALJGG,SIM4D,SUECGES,SUMDFCE.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        BILL HECKLEY : 90-11-20 GRID POINT PROCESSING OF JG
!        Implantation sorties diagnostics DDH, A.Joly, 1/91
!        Mats Hamrud  : 91-04-01 IO scheme introduced
!        Modified : 91-10-15 Bill Heckley and Mats Hamrud ECMWF
!                            Use of MIOLIB for IO on forecast error files
!        R. El Khatib : 92-09-16 calls to REMARK2 during integration moved
!                            to CNT4
!        J.N. Thepaut : 92-11-26 new buffer for observations.
!        D. Giard     : 94-01-24 no zonal diagnostics if nnmi iteration
!        M.Hamrud     : 93-11-18 Only one Fourier file
!        R. El Khatib : 94-04-06 Full-POS implementation
!        L. Isaksen   : 95-06-06 Reordering of spectral arrays
!        R. El Khatib : 95-08-28 Off-line reprod. for pp. on gridpoint upper air
!        MPP Group    : 95-10-01 Adapted for Message Passing
!        R. El Khatib : 95-11-21 Off-line reprod. for pp. on gridpoint upper air
!        M.Hamrud     : 95-10-30 New form for CDCONF
!        F. Bouttier  : 95-12-28 Clean calls to OBSV using config string
!        M. Fisher    : 96-05-10 use OBSV config 'AD' if L131TL=.T.
!        D. Giard     : 96-05-29 CDCONF(4)='X'
!        K. YESSAD    : 97-03    parallelisation of FULL-POS.
!        D. Dent      : 97-10    USER_CLOCK
!        R. El Khatib : 97-11-27 Full-POS cleanups.
!        R. El Khatib : 98-01-29 subroutine PRESPFPOS ; cleanup fpos in-line
!        Modified : 98-06-08 P. LeMoigne  - Phasing with CY19 of Arpege/Ifs
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*9 CDCONF

!   1 : configuration of IOPACK     IO
!   2 : configuration of LTINV      inverse Legendre transform
!   3 : configuration of FTINV      inverse Fourier transform
!   4 : configuration of GPC        grid point computations
!   5 : configuration of POS        post processing
!   6 : configuration of OBS        grid point calculations for analysis
!   7 : configuration of FTDIR      direct Fourier transform
!   8 : configuration of LTDIR      direct Legendre transform
!   9 : configuration of SPC        spectral space computations

      INTEGER GETHWM
      LOGICAL    :: LLRESP=.FALSE.

C !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
C
      COMMON/UVSEJF/ RMEANU(JPMXLE), RMEANV(JPMXLE)
C
C !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
!      -----------------------------------------------------------

!*       0.    VARIOUS INITIALIZATION
!              ----------------------

      CALL USER_CLOCK(PELAPSED_TIME=ZWT,PTOTAL_CP=ZCT,
     +                PVECTOR_CP=ZVT)
      ZCT=ZCT-RSTART
      ZVT=ZVT-RVSTART
      ZWT=ZWT-RTIMEF
      RSTART=RSTART+ZCT
      RVSTART=RVSTART+ZVT
      RTIMEF=RTIMEF+ZWT
      IF(NCONF/100.NE.3)THEN
        ZJUM=10.**(INT(LOG10(REAL(MAX(NSTOP-NSTART,1))))+1)
        IJUM=NINT(MAX(ZJUM/100.,1.))
        IF(NSTEP-NSTART.LE.10.OR.MOD(NSTEP,IJUM).EQ.0.OR.NCONF.EQ.1)THEN
          IF(LCRAYPVP) THEN
            WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPO   '',A9,4F8.3)')
     &       NSTEP,CDCONF,ZVT,ZCT,ZWT,ZCT/ZWT
          ELSE
            WRITE(NULOUT,'('' NSTEP ='',I6,'' STEPO   '',A9,4F8.3,I12)')
     &       NSTEP,CDCONF,ZVT,ZCT,ZWT,ZCT/ZWT,GETHWM()
          ENDIF
        ENDIF
      ENDIF

      IF (LOPDIS) THEN
        CALL OPDIS(CDCONF,'STEPO   ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
      ENDIF

      LLVPP=(CDCONF(5:5).EQ.'B').OR.(CDCONF(5:5).EQ.'H')
     &  .OR.(CDCONF(5:5).EQ.'V').OR.(CDCONF(5:5).EQ.'T')
     &  .OR.(CDCONF(5:5).EQ.'S').OR.(CDCONF(5:5).EQ.'M')
     &  .OR.(CDCONF(5:5).EQ.'Y').OR.(CDCONF(5:5).EQ.'L')
      LLHFP=(CDCONF(5:5).EQ.'A').OR.(CDCONF(5:5).EQ.'Z')
     &  .OR.(CDCONF(5:5).EQ.'E')
      LLFGAT=(NCONF.EQ.1).AND.(NSTOP.LE.1).AND.(NTSLOTNO.GT.1)
     &       .AND.LOBSC1

!     ------------------------------------------------------------------

!*       1.    IO (TRAJECTORY,POST-PROC.,RESTART)
!              ----------------------------------

      IF(CDCONF(1:1).NE.'0')THEN
        CALL USER_CLOCK(PELAPSED_TIME=ZWT)
        CALL IOPACK(CDCONF(1:1))
        CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZWT)
        TIMARI(9)=TIMARI(9)+ZWT
      ENDIF

      IF (ALLOCATED(SPAUX)) THEN
        DEALLOCATE(SPAUX)
        IF (LALLOPR) WRITE(NULOUT,9991) 'SPAUX    '
      ENDIF
      IF (CFPFMT.EQ.'MODEL'.AND.ALLOCATED(SPDFP)) THEN
        DEALLOCATE(SPDFP)
        IF (LALLOPR) WRITE(NULOUT,9991) 'SPDFP    '
      ENDIF
      IF (ALLOCATED(GDFPBUF)) THEN
        DEALLOCATE(GDFPBUF)  
        IF (LALLOPR) WRITE(NULOUT,9991) 'GDFPBUF  '
      ENDIF

!     Prepare for post-processing
      IF (LFPOS.OR.LLVPP.OR.LLRESP) THEN
        CALL PRESPFPOS(CDCONF(2:2),LLVPP,LLHFP,LLRESP)
      ENDIF

!     ------------------------------------------------------------------

!*       2.    INVERSE LEGENDRE TRANSFORMS.
!              ----------------------------

      IF (ALLOCATED(SPBFP).AND.(CDCONF(2:2).NE.'P')) THEN
        DEALLOCATE (SPBFP)
        IF (LALLOPR) WRITE(NULOUT,9991) 'SPBFP    '
      ENDIF
      IF (ALLOCATED(SPAFP).AND.(CDCONF(2:2).NE.'P')) THEN
        DEALLOCATE (SPAFP)
        IF (LALLOPR) WRITE(NULOUT,9991) 'SPAFP    '
      ENDIF

      IF(CDCONF(2:2).NE.'0') THEN
        CALL USER_CLOCK(PELAPSED_TIME=ZWT)
        IF (.NOT.LELAM) THEN
          CALL LTINVH(CDCONF(2:2))
        ELSE
          CALL ELINVH(CDCONF(2:2))
        ENDIF
        CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZWT)
        TIMARI(2)=TIMARI(2)+ZWT
      ENDIF

!     ------------------------------------------------------------------

!*       3.   FOURIER TRANSFORMS  AND GRIDPOINT COMPUTATIONS.
!             -----------------------------------------------

      IF(CDCONF(3:7).NE.'00000') THEN

        CALL USER_CLOCK(PELAPSED_TIME=ZWT)
        TIMARI(3)=TIMARI(3)-ZWT
        NTNDPNT=0

        IF(ALLOCATED(SPBFP)) THEN
          DEALLOCATE(SPBFP)  
          IF (LALLOPR) WRITE(NULOUT,9991) 'SPBFP    '
        ENDIF
        IF(ALLOCATED(SPAFP)) THEN
          DEALLOCATE(SPAFP)  
          IF (LALLOPR) WRITE(NULOUT,9991) 'SPAFP    '
        ENDIF

        IF((NCONF.EQ.1).AND.(ALLOCATED(SPA3)).AND..NOT.LLFGAT) THEN
          DEALLOCATE(SPA3)   
          IF (LALLOPR) WRITE(NULOUT,9991) 'SPA3     '
        ENDIF    

        IF (LLVPP) THEN
          IF (NLENAUXB.GT.0.AND..NOT.ALLOCATED(GAUXBUF)) THEN
            ALLOCATE(GAUXBUF(NLENAUXB))
            IF (LALLOPR) WRITE(NULOUT,9990) 'GAUXBUF  ',
     &         SIZE(GAUXBUF),SHAPE(GAUXBUF)
          ENDIF 
          IF (CDCONF(5:5).EQ.'L'.OR.CDCONF(5:5).EQ.'Y') THEN
            IF (NFPDYNB.LT.NDYNFPB) THEN
              CALL ABOR1('OVERFLOW IS EXPECTED ON GDFPBUF !')
            ENDIF
            IF (NLENDFPBL.GT.0.AND..NOT.ALLOCATED(GDFPBUF)) THEN
              ALLOCATE(GDFPBUF(NLENDFPBL))
              IF (LALLOPR) WRITE(NULOUT,9990) 'GDFPBUF  ',
     &           SIZE(GDFPBUF),SHAPE(GDFPBUF)
            ENDIF
          ENDIF
        ENDIF
        IF (LLHFP) THEN
          IF (NFPDYNB.LT.NDYNFPB) THEN
            CALL ABOR1('OVERFLOW IS EXPECTED ON GDFPBUF !')
          ENDIF
          IF (NLENDFPBL.GT.0.AND..NOT.ALLOCATED(GDFPBUF)) THEN
            ALLOCATE(GDFPBUF(NLENDFPBL))
            IF (LALLOPR) WRITE(NULOUT,9990) 'GDFPBUF  ',
     &         SIZE(GDFPBUF),SHAPE(GDFPBUF)
          ENDIF
          IF (CDCONF(5:5).EQ.'Z'.OR.CDCONF(5:5).EQ.'E') THEN
            IF (NLENAFPBL.GT.0.AND..NOT.ALLOCATED(AFPBUF)) THEN
              ALLOCATE(AFPBUF(NLENAFPBL))
              IF (LALLOPR) WRITE(NULOUT,9990) 'AFPBUF   ',
     &           SIZE(AFPBUF),SHAPE(AFPBUF)
            ENDIF
          ENDIF
        ENDIF

        CALL SCAN2H(CDCONF)

        IF (LLHFP.AND.ALLOCATED(GAUXBUF)) THEN
          DEALLOCATE(GAUXBUF)
          IF (LALLOPR) WRITE(NULOUT,9991) 'GAUXBUF  '
        ENDIF
        IF (CDCONF(5:5).EQ.'L'.OR.CDCONF(5:5).EQ.'Y') THEN
          IF (NLENAFPBL.GT.0) THEN
            DEALLOCATE(AFPBUF)
            IF (LALLOPR) WRITE(NULOUT,9991) 'AFPBUF  '
          ENDIF
        ENDIF
        CALL USER_CLOCK(PELAPSED_TIME=ZWT)
        TIMARI(3)=TIMARI(3)+ZWT

      ENDIF

!     ------------------------------------------------------------------

!*       4.    JO COMPUTATION
!              --------------

      IF(LOBS.AND.(CDCONF(6:6).EQ.'C'.OR.CDCONF(6:6).EQ.'V')
     &       .AND..NOT.(LOBSREF.AND.L131TL.AND.LOBSTL)
     &       .AND..NOT.(LMESSP.AND.LOBSC1.OR.(
     &        (NCONF.EQ.131).AND.(LOBSREF)))) THEN

!       Decide on whether to do direct and/or adjoint Jo computations
        IF (LCANARI) THEN
          CALL OBSV('DI')
        ELSEIF (LOBSC1.OR.((NCONF.EQ.131).AND.(LOBSREF))) THEN
          CALL OBSV('DI')
        ELSEIF ((NCONF.EQ.101).OR.(NCONF.EQ.151)) THEN
          CALL OBSV('DA')
        ELSEIF ((NCONF.EQ.131).AND..NOT.LOBSREF) THEN
          IF (L131TL) THEN
            CALL OBSVAD
          ELSE
            IF (.NOT.LOBSTL) THEN
              CALL OBSV('DA')
            ELSE
              CALL ABOR1('STEPO ERROR : TL OBS OPER NEEDS TL MODEL')
            ENDIF
          ENDIF
        ELSE
          CALL ABOR1('STEPO ERROR : UNKNOWN WAY TO USE OBSERVATIONS')
        ENDIF

        IF(LOBSIO.AND..NOT.LCANARI) THEN
          WRITE(NULOUT,'('' ** WRITE-OUT OBS. (CMA) '')')
          WRITE(NULOUT,'(''    FILE UNIT NO.: '',I4)')
     &          NCMAFL  (NTSLOTNO)
          WRITE(NULOUT,'(''    FILE NAME    : '',A)')
     &          CMAFILES(NTSLOTNO)
          IADDRC=NTSLPT(NTSLOTNO)+1
          CALL WRITEOBA(NCMAFL(NTSLOTNO),CMAFILES(NTSLOTNO),
     &                  NTSLOTNO,IADDRC)
        ELSEIF(.NOT.LCANARI) THEN
          CALL UPDOBS(NTSLOTNO)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       5.    DIAGNOSTICS.
!              ------------

      IF (CDCONF(4:4).NE.'0') THEN

        IF (NCONF.EQ.1.AND.CDCONF(4:4).NE.'E'.AND.CDCONF(4:4).NE.'M'
     &       .AND.CDCONF(4:4).NE.'X')
     &    THEN
          CALL USER_CLOCK(PELAPSED_TIME=ZWT)
          CALL ZODIA
          IF (LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP) THEN
            CALL POSDDH
          ENDIF
          IF ( LSDDH .AND. LHDVRF ) THEN
            CALL CPCUVDH
          ENDIF
          CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZWT)
          TIMARI(8)=TIMARI(8)+ZWT
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       8.    DIRECT LEGENDRE TRANSFORMS.
!              ---------------------------

      IF(CDCONF(8:8).NE.'0')THEN
        IF (CDCONF(8:8).EQ.'P')THEN
          IF(.NOT.ALLOCATED(SPAFP)) THEN
            ALLOCATE(SPAFP(NFPSPA,NSPEC2)) 
            IF (LALLOPR) WRITE(NULOUT,9990) 'SPAFP    ',SIZE(SPAFP),
     &         SHAPE(SPAFP)
          ENDIF
          IF(.NOT.ALLOCATED(SPDFP)) THEN
            ALLOCATE(SPDFP(NFPSPD,NSPEC2))
            IF (LALLOPR) WRITE(NULOUT,9990) 'SPDFP    ',SIZE(SPDFP),
     &         SHAPE(SPDFP)
          ENDIF
        ELSE
          IF(NCONF.EQ.1.AND..NOT.ALLOCATED(SPA3)) THEN
            CALL SUALSPA
          ENDIF
          IF (CDCONF(8:8).EQ.'B' .OR. CDCONF(8:8).EQ.'C') THEN
            IF(.NOT.ALLOCATED(SPAUX)) THEN
              ALLOCATE(SPAUX(NFLSUR,NSPEC2,NSAUX))
              IF (LALLOPR) WRITE(NULOUT,9990) 'SPAUX    ',
     &           SIZE(SPAUX),SHAPE(SPAUX)
            ENDIF
          ENDIF
        ENDIF

        CALL USER_CLOCK(PELAPSED_TIME=ZWT)
        IF (.NOT.LELAM) THEN
          CALL LTDIRH(CDCONF(8:8))
        ELSE
          CALL ELDIRH(CDCONF(8:8))
        ENDIF
        CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZWT)
        TIMARI(4)=TIMARI(4)+ZWT
      ENDIF

!     ------------------------------------------------------------------

!*       9.    SPECTRAL COMPUTATIONS.
!              ----------------------

      IF(CDCONF(9:9).NE.'0')THEN
        IF (CFPFMT.NE.'MODEL') THEN
          IF ((CDCONF(9:9).EQ.'P').AND.(NFPSPD.GT.0)) THEN
!           IF (LFPFIL) THEN
!             CALL FPFILTER
!           ENDIF
            IF (NFPSPB.GT.0.AND..NOT.ALLOCATED(SPBFP)) THEN
              ALLOCATE(SPBFP(NFPSPB,NSPEC2))
              IF (LALLOPR) WRITE(NULOUT,9990) 'SPBFP    ',
     &           SIZE(SPBFP),SHAPE(SPBFP)
            ENDIF
          ENDIF
        ENDIF

        CALL USER_CLOCK(PELAPSED_TIME=ZWT)
        IF (.NOT.LELAM) THEN
          CALL SPCH(CDCONF(9:9))
        ELSE
!*      iteration of S.-I. solver if required
          IF ((LNHDYN.OR.LRUBC).AND.(NSITER.GT.0)) THEN
            IF (CDCONF(9:9).EQ.'N') THEN
              CALL ESPAWR
            ELSEIF (CDCONF(4:4).EQ.'N') THEN
              CALL ESPAY(CDCONF(9:9))
            ENDIF
          ENDIF
!*      standard spectral computations 
          CALL ESPCH(CDCONF(9:9))
        ENDIF
        CALL USER_CLOCK(PELAPSED_TIME_SINCE=ZWT)
        TIMARI(5) = TIMARI(5) + ZWT

        IF (ALLOCATED(SPDFP).AND.CFPFMT.NE.'MODEL') THEN
          DEALLOCATE (SPDFP)
          IF (LALLOPR) WRITE(NULOUT,9991) 'SPDFP    '
        ENDIF           
!       IF (CFPFMT.NE.'MODEL') THEN
!         IF ((CDCONF(9:9).EQ.'P').AND.(NFPSPD.GT.0).AND.LFPFIL) THEN
!           DEALLOCATE(RFPMAT)
!           IF (LALLOPR) WRITE(NULOUT,9991) 'RFPMAT   '
!         ENDIF
!       ENDIF
      ENDIF

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE STEPO
