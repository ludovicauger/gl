      SUBROUTINE SCAN2H(CDCONF)


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLSUR   ,
     &            NFLEVG   ,NPROMA   ,NSMAX    ,NGPBLKS  ,LGPUA    ,
     &            NFPAUXB
      USE YOMCT0   , ONLY : NCONF    ,NTASKS   ,NFFTCR   ,NSTOP    ,
     &            NPROC    ,LMLTSK   ,LIOFOU1  ,LIOTMDT  ,LIODTND  ,
     &            LIOFOU15 ,LIOGPP   ,LIOCFU   ,LIOXFU   ,LIOGPUA  ,
     &            LSLAG    ,LRPOLE   ,LMLTTH   ,LFPOS    ,LIOGAUX  ,
     &            LOBSC1   ,LMESSP   ,LALLOPR
      USE YOMJG    , ONLY : LIOFCE   ,NIOFCE
      USE YOMFFT   , ONLY : NFFTW
      USE YOMLDDH  , ONLY : LHDOUFG  ,LHDOUFZ  ,LHDOUFD  ,LHDOUP
      USE YOMMUL   , ONLY : NTSKCA   ,MLAT     ,NSTKSZ   ,NSTKINC
      USE YOMIOS   , ONLY : LTRACEIO ,NIOFOU1  ,NIOFOU15 ,NBLIOIFB5,
     &            NBLIOIFD5,NIOBFIF5 ,NIOBFF   ,NBLIOF   ,NIOTMDT  ,
     &            NBLIOT9  ,NIOBFT9  ,NIOGPUA  ,NIODTND  ,NBLIOAT  ,
     &            NIOBFAT  ,NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NIOCFU   ,
     &            NBLIOCF  ,NIOBFCF  ,NIOXFU   ,NBLIOXF  ,NIOBFXF  ,
     &            NIOGAUX  ,NBLIOGX  ,NIOBFGX
      USE YOMIOP   , ONLY : LIOTRPH  ,NIOGP95
      USE YOMSC2   , ONLY : NBFPSL1  ,NBFPSL2  ,NBFPOB1  ,NBFPFP1  ,
     &            NBFPFP2  ,NSC2EV   ,NSC2EVO  ,NSC2EVH  ,NSLWIDE  ,
     &            NSLB1    ,NSLB2    ,NOBB1    ,NFLDSLB1 ,NFLDSLB2 ,
     &            NFLDOBB1 ,NFPB1    ,NFPB2
      USE YOMCFU   , ONLY : LCUMFU
      USE YOMXFU   , ONLY : LXFU
      USE YOMDYN   , ONLY : TSTEP    ,LFREIN
      USE YOMVX    , ONLY : NVXTSK   ,VMAX     ,VMOXM
      USE YOMCST   , ONLY : R1SA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMFP4   , ONLY : NAUXFPB  ,NGT0FPB  ,NPHYFPB  ,NCFUFPB  ,
     &            NXFUFPB
      USE YOMFPIOS , ONLY : NIOFPR   ,NBLIOFPR ,NIOBFFPR ,NIOFPW   ,
     &            NBLIOFPW ,NIOBFFPW ,NIOFPD   ,NBLIOFPD ,NIOBFFPD ,
     &            NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NIOFPA   ,NBLIOFPA ,
     &            NIOBFFPA ,LIOFPR   ,LIOFPW   ,LIOFPD   ,LIOFPP   ,
     &            LIOFPA
      USE YOMFPSC2 , ONLY : NFPTBSRL
      USE PTRFPB2  , ONLY : NFPVT0
      USE YOMVAR   , ONLY : NIOANE   ,LIOANE
      USE YOMAUXB  , ONLY : GAUXBUF  ,NLENAUXB

#ifdef DOC

!**** *SCAN2H* - Caller for SCAN2M*

!     Purpose.
!     --------
!        Prepare for calling SCAN2M by setting
!        up IO-scheme etc. Call SCAN2M - multi-tasking interface
!        to Fourier and grid-point computations.

!**   Interface.
!     ----------
!        *CALL* *SCAN2H(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SCAN2MSM/DM  - comp. in fourier/grid-point space
!     ----------   BUFUSER - Multi tasking trace history (Cray libs)
!                  MIOBUFR - MIO routine (see doc)
!                  MIOSREC - MIO routine (see doc)
!                  MIOPRTAB- MIO routine (see doc)
!                  ZERODDH - zero DDH fields
!                  USER_CLOCK - timing

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!        R. El Khatib : 93-05-10 Spectral brake"
!        Modified : 93-01-18 M.Hamrud (use only one Fourier file)
!        Modified by K. YESSAD and R. EL KHATIB: 18/02/1994:
!                         Harmonisation of enhanced diffusions (LFREIN).
!        Modified : 94-04-05 Ryad El Khatib (Full-POS implementation)
!        Modified : 94-04-08 M.Hamrud (upper air grid point workfile)
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified by D. Dent (OCTOBER 1997): replace SECOND by USER_CLOCK
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)


      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*9 CDCONF
      CHARACTER*8 CLINFO
      REAL,ALLOCATABLE :: ZSLBUF1(:,:,:), ZSLBUF2(:,:,:), ZOBBUF1(:,:,:)
      REAL,ALLOCATABLE :: ZFPBUF1(:,:,:), ZFPBUF2(:,:,:)
      EXTERNAL SCAN2MSM
!     ------------------------------------------------------------------

!*       1.    CALL COMPUTATIONS DONE IN GRID-POINT/FOURIER SPACE.
!              ---------------------------------------------------

      IF (NCONF.EQ.1) THEN
        IF (LHDOUFG.OR.LHDOUFZ.OR.LHDOUFD.OR.LHDOUP) CALL ZERODDH
      ENDIF
      IF (LFREIN.AND.(CDCONF(4:4).NE.'0')) THEN
!       Reset max wind*map factor
        VMAX(:)=0.0
        IF (.NOT.LMESSP) THEN
          VMOXM(:,:)=0.0
        ENDIF
      ENDIF

      LLHFP=(CDCONF(5:5).EQ.'A').OR.(CDCONF(5:5).EQ.'Z')
     &  .OR.(CDCONF(5:5).EQ.'P').OR.(CDCONF(5:5).EQ.'C')
     &  .OR.(CDCONF(5:5).EQ.'X').OR.(CDCONF(5:5).EQ.'E')

!*       1.1   INITIALIZE IO-SCHEME.

      IF (LIOFOU1) THEN
        IMAXRECS=NDGL
        CALL MIOBUFR(NIOFOU1,NIOBFF,ZDUM,ZDUM,NBLIOF)
        CALL MIOSREC(NIOFOU1,0,0,IMAXRECS,NBLIOF,0)
      ENDIF
      IF (LIOFOU15.AND.(CDCONF(3:3).EQ.'C'.OR.CDCONF(3:3).EQ.'D')) THEN
        IMAXRECS=NDGL
        IF (CDCONF(3:3).EQ.'C') THEN
          CALL MIOBUFR(NIOFOU15,NIOBFIF5,ZDUM,ZDUM,NBLIOIFD5)
          CALL MIOSREC(NIOFOU15,0,0,IMAXRECS,NBLIOIFD5,0)
        ELSE
          CALL MIOBUFR(NIOFOU15,NIOBFIF5,ZDUM,ZDUM,NBLIOIFB5)
          CALL MIOSREC(NIOFOU15,0,0,IMAXRECS,NBLIOIFB5,0)
        ENDIF
      ENDIF
      IF (LIOTMDT) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOTMDT,NIOBFT9,ZDUM,ZDUM,NBLIOT9)
        CALL MIOSREC(NIOTMDT,IREADS,0,IMAXRECS,0,0)
      ENDIF
      IF (LIOTRPH) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOGP95,NIOBFT9,ZDUM,ZDUM,NBLIOT9)
        CALL MIOSREC(NIOGP95,IREADS,0,IMAXRECS,0,0)
      ENDIF
      IF (LIOGPUA.AND.LGPUA) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        IDUM=1
        CALL MIOBUFR(NIOGPUA,IDUM,ZDUM,ZDUM,IDUM)
        CALL MIOSREC(NIOGPUA,IREADS,0,IMAXRECS,0,0)
      ENDIF
      IF (LIODTND) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIODTND,NIOBFAT,ZDUM,ZDUM,NBLIOAT)
        CALL MIOSREC(NIODTND,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF (LIOGPP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
        CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF (LIOCFU.AND.LCUMFU) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOCFU,NIOBFCF,ZDUM,ZDUM,NBLIOCF)
        CALL MIOSREC(NIOCFU,IREADS,0,IMAXRECS,0,0)
      ENDIF
      IF (LIOXFU.AND.LXFU) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOXFU,NIOBFXF,ZDUM,ZDUM,NBLIOXF)
        CALL MIOSREC(NIOXFU,IREADS,0,IMAXRECS,0,0)
      ENDIF
      IF (LIOFPR.AND.LLHFP) THEN
        IREADS=0
        CALL MIOBUFR(NIOFPR,NIOBFFPR,ZDUM,ZDUM,NBLIOFPR)
        CALL MIOSREC(NIOFPR,IREADS,0,NFPTBSRL,0,0)
      ENDIF
      IF (LIOFPW.AND.LLHFP) THEN
        IREADS=0
        CALL MIOBUFR(NIOFPW,NIOBFFPW,ZDUM,ZDUM,NBLIOFPW)
        CALL MIOSREC(NIOFPW,IREADS,0,NFPTBSRL,0,0)
      ENDIF
      IF (LIOFPD.AND.(CDCONF(5:5).EQ.'A'.OR.CDCONF(5:5).EQ.'Z'.OR.
     &                CDCONF(5:5).EQ.'E')) THEN
        IREADS=0
        CALL MIOBUFR(NIOFPD,NIOBFFPD,ZDUM,ZDUM,NBLIOFPD)
        CALL MIOSREC(NIOFPD,IREADS,0,NFPTBSRL,0,0)
      ENDIF
      IF (LIOFPA.AND.(CDCONF(5:5).EQ.'Z'.OR.CDCONF(5:5).EQ.'E'.OR.
     &                CDCONF(5:5).EQ.'L'.OR.CDCONF(5:5).EQ.'Y')) THEN
        IREADS=0
        CALL MIOBUFR(NIOFPA,NIOBFFPA,ZDUM,ZDUM,NBLIOFPA)
        CALL MIOSREC(NIOFPA,IREADS,0,NFPTBSRL,0,0)
      ENDIF
      IF (LIOFPP.AND.(CDCONF(5:5).EQ.'P'.OR.CDCONF(5:5).EQ.'C'.OR.
     &    CDCONF(5:5).EQ.'X')) THEN
        IREADS=0
        CALL MIOBUFR(NIOFPP,NIOBFFPP,ZDUM,ZDUM,NBLIOFPP)
        CALL MIOSREC(NIOFPP,IREADS,0,NFPTBSRL,0,0)
      ENDIF
      IF (LIOGAUX.AND.NFPAUXB.GT.0.AND.CDCONF(5:5).NE.'0') THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOGAUX,NIOBFGX,ZDUM,ZDUM,NBLIOGX)
        CALL MIOSREC(NIOGAUX,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF (LIOFCE.AND.(CDCONF(6:6).EQ.'G'.OR.CDCONF(6:6).EQ.'W'.OR.
     &                CDCONF(6:6).EQ.'X'.OR.CDCONF(6:6).EQ.'Y'.OR.
     &                CDCONF(6:6).EQ.'Z'    )) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        IDUM=1
        CALL MIOBUFR(NIOFCE,IDUM,ZDUM,ZDUM,IDUM)
        CALL MIOSREC(NIOFCE,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF (LIOANE.AND.(CDCONF(6:6).EQ.'A'.OR.CDCONF(6:6).EQ.'B')) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        IDUM=1
        CALL MIOBUFR(NIOANE,IDUM,ZDUM,ZDUM,IDUM)
        CALL MIOSREC(NIOANE,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF (LTRACEIO) THEN
        CALL MIOPRTAB(0,0)
      ENDIF

!*    1.2   ALLOCATE BUFFERS,RESET BUFFER POINTERS

      IF (.NOT.LMESSP) THEN
        DO J=1,NSLB1
          NBFPSL1(1,J)=-99
          NBFPSL1(2,J)=0
        ENDDO
        DO J=1,NSLB2
          NBFPSL2(1,J)=-99
          NBFPSL2(2,J)=0
        ENDDO

        IF (LSLAG) THEN
          ALLOCATE(ZSLBUF1(NPROMA,NFLDSLB1,NSLB1))
          IF (LALLOPR) WRITE(NULOUT,8) 'ZSLBUF1  ',SIZE(ZSLBUF1),
     &      SHAPE(ZSLBUF1)
        ENDIF   
        IF (.NOT.LFPOS.OR.(NSTOP.GT.0).AND..NOT.ALLOCATED(ZSLBUF2)) THEN
          ALLOCATE(ZSLBUF2(NPROMA,NFLDSLB2,NSLB2))
          IF (LALLOPR) WRITE(NULOUT,8) 'ZSLBUF2  ',SIZE(ZSLBUF2),
     &      SHAPE(ZSLBUF2)
        ENDIF

        IF (LOBSC1.OR.NCONF/100.EQ.1.OR.
     &    NCONF/100.EQ.3.OR.NCONF/100.EQ.7) THEN
          ALLOCATE(ZOBBUF1(NPROMA,NFLDOBB1,NOBB1))
          IF (LALLOPR) WRITE(NULOUT,8) 'ZOBBUF1  ',SIZE(ZOBBUF1),
     &      SHAPE(ZOBBUF1)
          DO J=1,NOBB1
            NBFPOB1(1,J)=-99
            NBFPOB1(2,J)=0
          ENDDO
          IOBB1=NOBB1
        ELSE
          IOBB1=0
        ENDIF
      ENDIF

      IDIM2FP1=0
      IF (LLHFP) THEN
        IF (CDCONF(5:5).EQ.'A'.OR.CDCONF(5:5).EQ.'Z'.OR.
     &   CDCONF(5:5).EQ.'E') THEN
          IDIM2FP1=NGT0FPB+NAUXFPB
        ELSEIF (CDCONF(5:5).EQ.'P'.OR.CDCONF(5:5).EQ.'C'.OR.
     &     CDCONF(5:5).EQ.'X') THEN
          IDIM2FP1=NPHYFPB+NCFUFPB+NXFUFPB
        ENDIF
      ENDIF
      IF (LLHFP.AND.(.NOT.LMESSP)) THEN
        IF (CDCONF(5:5).EQ.'A'.OR.CDCONF(5:5).EQ.'Z'.OR.
     &   CDCONF(5:5).EQ.'E') THEN
          IF (.NOT.ALLOCATED(ZFPBUF1)) THEN
            ALLOCATE(ZFPBUF1(NPROMA,IDIM2FP1,NFPB1))
            IF (LALLOPR) WRITE(NULOUT,8) 'ZFPBUF1  ',SIZE(ZFPBUF1),
     &       SHAPE(ZFPBUF1)
          ENDIF 
          IF (CDCONF(5:5).EQ.'Z'.OR.CDCONF(5:5).EQ.'E') THEN
            IF (.NOT.ALLOCATED(ZFPBUF2)) THEN
              ALLOCATE(ZFPBUF2(NPROMA,NFPVT0,NFPB2))
              IF (LALLOPR) WRITE(NULOUT,8) 'ZFPBUF2',SIZE(ZFPBUF2),
     &         SHAPE(ZFPBUF2)
            ENDIF 
          ENDIF
        ELSEIF (CDCONF(5:5).EQ.'P'.OR.CDCONF(5:5).EQ.'C'.OR.
     &     CDCONF(5:5).EQ.'X') THEN
          IF (.NOT.ALLOCATED(ZFPBUF1)) THEN
            ALLOCATE(ZFPBUF1(NPROMA,NPHYFPB+NCFUFPB+NXFUFPB,NFPB1))
            IF (LALLOPR) WRITE(NULOUT,8) 'ZFPBUF1  ',SIZE(ZFPBUF1),
     &       SHAPE(ZFPBUF1)
          ENDIF
          IF (.NOT.ALLOCATED(ZFPBUF2)) THEN
            ALLOCATE(ZFPBUF2(NPROMA,NFPVT0,NFPB2))
            IF (LALLOPR) WRITE(NULOUT,8) 'ZFPBUF2',SIZE(ZFPBUF2),
     &       SHAPE(ZFPBUF2)
          ENDIF
        ENDIF
        DO J=1,NFPB1
          NBFPFP1(1,J)=-99
          NBFPFP1(2,J)=0
        ENDDO
        DO J=1,NFPB2
          NBFPFP2(1,J)=-99
          NBFPFP2(2,J)=0
        ENDDO
      ENDIF

!*    1.2.1 ALLOCATE AUXILIARY BUFFER FOR PRESSURE LEVEL POST PROCESSING

      CALL INI1SCAN2M(CDCONF,NCONF,LLDUM,LLDUM,LLVFP,LLDUM,LLDUM)
      IF (.NOT.LFPOS.AND..NOT.ALLOCATED(GAUXBUF).AND.LLVFP) THEN
        ALLOCATE(GAUXBUF(NLENAUXB))
        IF (LALLOPR) WRITE(NULOUT,8) 'GAUXBUF  ',SIZE(GAUXBUF),
     &   SHAPE(GAUXBUF)
      ENDIF

!*    1.3   MULTI-TASKING

      IF (LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(66,CLINFO)
      ENDIF
      IWORK=NDLSUR*NFFTW*NFFTCR
      MLAT=NDGSA-1
      IF (LMLTSK) THEN
        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          NTSKCA(5,JROC)=NSTKSZ
          NTSKCA(7,JROC)=NSTKINC
#ifdef SX4
          CALL PTFORK(NTSKCA(2,JROC),NTSKCA(3,JROC),
     &     SCAN2MSM,CDCONF,IWORK,IDIM2FP1,
#else
          CALL TSKSTART(NTSKCA(1,JROC),SCAN2MSM,CDCONF,IWORK,IDIM2FP1,
#endif
     &     ZSLBUF1,ZSLBUF2,IOBB1,ZOBBUF1,ZFPBUF1,ZFPBUF2)
        ENDDO

        CALL SCAN2MSM(CDCONF,IWORK,IDIM2FP1,ZSLBUF1,ZSLBUF2,
     &              IOBB1,ZOBBUF1,ZFPBUF1,ZFPBUF2)

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO

        IF (NSLWIDE.NE.0.AND..NOT.LMESSP) THEN
          IF (LRPOLE) THEN
            IGLN=0
            IGLX=NDGL+1
          ELSE
            IGLN=1
            IGLX=NDGL
          ENDIF
          DO JGL=IGLN,IGLX
            CALL EVCLEAR(NSC2EV(JGL))
            CALL EVCLEAR(NSC2EVO(JGL))
          ENDDO
        ENDIF
        IF (LLHFP.AND..NOT.LMESSP) THEN
          IF (LRPOLE) THEN
            IGLN=0
            IGLX=NDGL+1
          ELSE
            IGLN=1
            IGLX=NDGL
          ENDIF
          DO JGL=IGLN,IGLX
            CALL EVCLEAR(NSC2EVH(JGL))
          ENDDO
        ENDIF
      ELSE
        IF (LMESSP) THEN
          CALL SCAN2MDM(CDCONF,IWORK,IDIM2FP1)
        ELSE
          CALL SCAN2MSM(CDCONF,IWORK,IDIM2FP1,ZSLBUF1,ZSLBUF2,
     &                IOBB1,ZOBBUF1,ZFPBUF1,ZFPBUF2)
        ENDIF
      ENDIF

!*    1.4   RELEASE SPACE

      IF (.NOT.LMESSP) THEN
        IF (LALLOPR.AND.ALLOCATED(ZSLBUF1)) WRITE(NULOUT,9) 'ZSLBUF1  '
        IF (ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
        IF (LALLOPR.AND.ALLOCATED(ZSLBUF2)) WRITE(NULOUT,9) 'ZSLBUF2  '
        IF (ALLOCATED(ZSLBUF2)) DEALLOCATE(ZSLBUF2)
        IF (LALLOPR.AND.ALLOCATED(ZOBBUF1)) WRITE(NULOUT,9) 'ZOBBUF1  '
        IF (ALLOCATED(ZOBBUF1)) DEALLOCATE(ZOBBUF1)
      ENDIF

      IF (LLHFP) THEN
        IF (LALLOPR.AND.ALLOCATED(ZFPBUF1)) WRITE(NULOUT,9) 'ZFPBUF1  '
        IF (ALLOCATED(ZFPBUF1)) DEALLOCATE(ZFPBUF1)
        IF (LALLOPR.AND.ALLOCATED(ZFPBUF2)) WRITE(NULOUT,9) 'ZFPBUF2  '
        IF (ALLOCATED(ZFPBUF2)) DEALLOCATE(ZFPBUF2)
      ENDIF

!*    1.5   MULTI-TASKING/IO DIAGNOSTICS

      IF (LTRACEIO) THEN
        CALL MIOPRTAB(0,0)
      ENDIF
      IF (LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(67,CLINFO)
      ENDIF

!*    1.6   MAX WIND DIAGNOSTIC

      IF (LFREIN.AND.CDCONF(4:4).NE.'0') THEN

!  Compute and communicate global VMAX for DM version

        IF (NPROC.GT.1) THEN
          CALL BROMAX(VMAX)
        ENDIF
        IF (.NOT.LMESSP) THEN
          DO JLEV=1,NFLEVG
            DO JJPROC=1,NVXTSK
              VMAX(JLEV)=MAX(VMAX(JLEV),VMOXM(JLEV,JJPROC))
            ENDDO
          ENDDO
        ENDIF
        DO JLEV=1,NFLEVG
          VMAX(JLEV)=SQRT(2.*VMAX(JLEV))
        ENDDO
        ZVMAX=MAXVAL(VMAX)
!        Compute max cfl criterion
        ZCFLX=TSTEP*SQRT(REAL(NSMAX*(NSMAX+1)))*R1SA*ZVMAX
        WRITE(NULOUT,FMT='('' CFL CRITERION = '',F6.3,
     &   '' MAX WIND*MAP FACTOR = '',F4.0)')ZCFLX,ZVMAX
      ENDIF

 8    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9    FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SCAN2H
