      SUBROUTINE SCAN2HAD(CDCONF)


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLSUR   ,
     &            NPROMA   ,NGPBLKS
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NTASKS   ,NFFTCR   ,LMLTSK   ,LIOFOU1  ,
     &            LIOTMDT  ,LIOFOU15 ,LIOGPP   ,LSLAG    ,
     &            LMLTTH   ,LMESSP   ,LALLOPR
      USE YOMJG    , ONLY : LIOFCE   ,NIOFCE
      USE YOMFFT   , ONLY : NFFTW
      USE YOMMUL   , ONLY : NTSKCA   ,MLAT     ,NSTKSZ   ,NSTKINC
      USE YOMIOS   , ONLY : LTRACEIO ,NIOFOU1  ,NIOFOU15 ,NBLIOIFB5,
     &            NBLIOIFD5,NIOBFIF5 ,NIOBFF   ,NBLIOF   ,NIOTMDT  ,
     &            NBLIOT9  ,NIOBFT9  ,NIOGPP   ,NBLIOGP  ,NIOBFGP
      USE YOMIOP   , ONLY : LIOTRPH  ,NIOGP95
      USE YOMSC2   , ONLY : NBFPSL1  ,NBFPSL2  ,NBFPOB1  ,NSC2EV   ,
     &            NSC2EVO  ,NSLWIDE  ,NSLB1    ,NSLB2    ,NOBB1    ,
     &            NFLDSLB1 ,NFLDSLB2 ,NFLDOBB1
      USE YOMSC2O  , ONLY : NSC2EVOU ,NSC2EVOV ,NSC2EVOT ,NSC2EVOQ ,
     &            NSC2EVOS
      USE YOMGEM   , ONLY : NGPTOT

#ifdef DOC

!**** *SCAN2HAD* - Caller for SCAN2MAD

!     Purpose.
!     --------
!        Prepare for calling SCAN2MAD by setting
!        up IO-scheme etc. Call SCAN2MAD - multi-tasking interface
!        to Fourier and grid-point computations.

!**   Interface.
!     ----------
!        *CALL* *SCAN2HAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SCAN2MAD  - comp. in fourier/grid-point space
!     ----------   BUFUSER - Multi tasking trace history (Cray libs)
!                  MIOBUFR - MIO routine (see doc)
!                  MIOSREC - MIO routine (see doc)
!                  MIOCREC - MIO routine (see doc)
!                  MIOPRTAB- MIO routine (see doc)
!                  MIOBLDIN- MIO routine (see doc)
!                  USER_CLOCK-timing

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-01
!        D. Giard : 93-05-24 CDCONF(8)='T'
!        Modified : 93-06-01 M.Hamrud (call to MIOBLDIN)
!        Modified : 93-01-18 M.Hamrud (use only one Fourier file)
!        Modified : 95-10-30 M.Hamrud (Change CDCONF def.)
!        Modified : 96-02-20 L.Isaksen (Message Passing option added)
!        Modified : 97-10-02 D.Dent    (SECOND replaced by USER_CLOCK)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)


      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*9 CDCONF
      CHARACTER*8 CLINFO
      INTEGER IADDRESS(NDGL),IRECLEN(NDGL)
      REAL,ALLOCATABLE :: ZSLBUF1(:,:,:), ZSLBUF2(:,:,:)
      REAL,ALLOCATABLE :: ZOBBUF1(:,:,:)
      EXTERNAL SCAN2MAD
!     ------------------------------------------------------------------

!*       1.    CALL COMPUTATIONS DONE IN GRID-POINT/FOURIER SPACE.
!              ---------------------------------------------------


!*       1.1   INITIALIZE IO-SCHEME.

      IF(LIOFOU1) THEN
        IMAXRECS=NDGL
        CALL MIOBUFR(NIOFOU1,NIOBFF,ZDUM,ZDUM,NBLIOF)
        CALL MIOSREC(NIOFOU1,0,0,IMAXRECS,NBLIOF,0)
      ENDIF   
      IF(LIOFOU15) THEN
        IMAXRECS=NDGL
        IF(CDCONF(3:3).EQ.'A') THEN
          CALL MIOBUFR(NIOFOU15,NIOBFIF5,ZDUM,ZDUM,NBLIOIFD5)
          CALL MIOSREC(NIOFOU15,0,0,IMAXRECS,NBLIOIFD5,0)
        ELSE
          CALL MIOBUFR(NIOFOU15,NIOBFIF5,ZDUM,ZDUM,NBLIOIFB5)
          CALL MIOSREC(NIOFOU15,0,0,IMAXRECS,NBLIOIFB5,0)
        ENDIF
      ENDIF
      IF(LIOTMDT) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOTMDT,NIOBFT9,ZDUM,ZDUM,NBLIOT9)
        CALL MIOSREC(NIOTMDT,IREADS,0,IMAXRECS,0,0)
      ENDIF
      IF(LIOTRPH) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOGP95,NIOBFT9,ZDUM,ZDUM,NBLIOT9)
        CALL MIOSREC(NIOGP95,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF(LIOGPP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
        CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF (LIOFCE .AND. (CDCONF(6:6).EQ.'G' .OR.
     &    CDCONF(6:6).EQ.'W' .OR. CDCONF(6:6).EQ.'X' .OR.
     &    CDCONF(6:6).EQ.'Y' .OR. CDCONF(6:6).EQ.'Z')) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        IDUM=1
        CALL MIOBUFR(NIOFCE,IDUM,ZDUM,ZDUM,IDUM)
        CALL MIOSREC(NIOFCE,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF(LTRACEIO) THEN
        CALL MIOPRTAB(0,0)
      ENDIF

!*       1.2   ZERO BUFFERS,RESET BUFFER POINTERS

      IF (LMESSP) THEN
        ISLB1=NGPBLKS
        ISLB2=NGPBLKS
        IBLOCKS=NGPBLKS
      ELSE
        ISLB1=NSLB1
        ISLB2=NSLB2
        IBLOCKS=1
      ENDIF

      IF(CDCONF(4:4).NE.'0')THEN
        IF(LSLAG) THEN
          ALLOCATE(ZSLBUF1(NPROMA,NFLDSLB1,ISLB1))
          IF (LALLOPR) WRITE(NULOUT,9990) 'ZSLBUF1  ',SIZE(ZSLBUF1),
     &     SHAPE(ZSLBUF1)
          ZSLBUF1(:,:,:)=0.
        ENDIF
        ALLOCATE(ZSLBUF2(NPROMA,NFLDSLB2,ISLB2))
        IF (LALLOPR) WRITE(NULOUT,9990) 'ZSLBUF2  ',SIZE(ZSLBUF2),
     &   SHAPE(ZSLBUF2)
        ZSLBUF2(:,:,:)=0.
        IF (.NOT.LMESSP) THEN
          DO J=1,NSLB1
            NBFPSL1(1,J)=-99
            NBFPSL1(2,J)=0
          ENDDO
          DO J=1,NSLB2
            NBFPSL2(1,J)=-99
            NBFPSL2(2,J)=0
          ENDDO
        ENDIF
      ENDIF
      IF(CDCONF(6:6).EQ.'V' .OR. CDCONF(6:6).EQ.'F') THEN
        IF (LMESSP) THEN
          IOBB1=(NGPTOT-1)/NPROMA+1
        ELSE
          IOBB1=NOBB1
        ENDIF
        ALLOCATE(ZOBBUF1(NPROMA,NFLDOBB1,IOBB1))
        IF (LALLOPR) WRITE(NULOUT,9990) 'ZOBBUF1  ',SIZE(ZOBBUF1),
     &   SHAPE(ZOBBUF1)
        ZOBBUF1(:,:,:)=0.0
        IF (.NOT.LMESSP) THEN
          DO J=1,NOBB1
            NBFPOB1(1,J)=-99
            NBFPOB1(2,J)=0
          ENDDO
        ENDIF
      ENDIF


!*    1.3   MULTI-TASKING

      IF(LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(82,CLINFO)
      ENDIF
      IWORK=NDLSUR*NFFTW*NFFTCR
      MLAT=NDGSA-1
      IF(CDCONF(6:6).EQ.'V') THEN
        LLAUXMLT=LMLTSK
        LMLTSK=.FALSE.
      ENDIF
      IF(LMLTSK) THEN
        DO JROC=1,NTASKS-1
          NTSKCA(3,JROC)=JROC
          NTSKCA(5,JROC)=NSTKSZ
          NTSKCA(7,JROC)=NSTKINC
          CALL TSKSTART(NTSKCA(1,JROC),SCAN2MAD,CDCONF,IWORK,
     &     ZSLBUF2,IBLOCKS,ISLB2,IOBB1,ZOBBUF1 )
        ENDDO

        CALL SCAN2MAD(CDCONF,IWORK,ZSLBUF2,IBLOCKS,
     &   ISLB2,IOBB1,ZOBBUF1)

        DO JROC=1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JROC))
        ENDDO

        IF(NSLWIDE.NE.0) THEN
          IGLN=1
          IGLX=NDGL
          DO JGL=IGLN,IGLX
            CALL EVCLEAR(NSC2EV(JGL))
            CALL EVCLEAR(NSC2EVO(JGL))
          ENDDO
          IF(CDCONF(6:6).EQ.'V' .OR. CDCONF(6:6).EQ.'F') THEN
            DO JGL=IGLN,IGLX
              CALL EVCLEAR(NSC2EVOU(JGL))
              CALL EVCLEAR(NSC2EVOV(JGL))
              CALL EVCLEAR(NSC2EVOT(JGL))
              CALL EVCLEAR(NSC2EVOQ(JGL))
              CALL EVCLEAR(NSC2EVOS(JGL))
            ENDDO
          ENDIF
        ENDIF
      ELSE
        CALL SCAN2MAD(CDCONF,IWORK,ZSLBUF2,IBLOCKS,
     &   ISLB2,IOBB1,ZOBBUF1)
      ENDIF
      IF(CDCONF(6:6).EQ.'V') THEN
        LMLTSK=LLAUXMLT
      ENDIF

!*    1.4   RELEASE SPACE

      IF(LALLOPR.AND.ALLOCATED(ZSLBUF1)) WRITE(NULOUT,9991) 'ZSLBUF1  '
      IF(ALLOCATED(ZSLBUF1)) DEALLOCATE(ZSLBUF1)
      IF(LALLOPR.AND.ALLOCATED(ZSLBUF2)) WRITE(NULOUT,9991) 'ZSLBUF2  '
      IF(ALLOCATED(ZSLBUF2)) DEALLOCATE(ZSLBUF2)
      IF(LALLOPR.AND.ALLOCATED(ZOBBUF1)) WRITE(NULOUT,9991) 'ZOBBUF1  '
      IF(ALLOCATED(ZOBBUF1)) DEALLOCATE(ZOBBUF1)

!*    1.5   MULTI-TASKING/IO DIAGNOSTICS

      IF(LTRACEIO) THEN
        CALL MIOPRTAB(0,0)
      ENDIF
      IF(LMLTTH) THEN
        CALL USER_CLOCK(PTOTAL_CP=ZSEC)
        ISEC=ZSEC*1000
        WRITE(CLINFO,'(I8.8)') ISEC
        CALL BUFUSER(83,CLINFO)
      ENDIF

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SCAN2HAD
