      SUBROUTINE WRFUDM(KNUMER)

!**** * WRFUDM  * - ROUTINE TO EXTRACT AND WRITE CUMULATED FLUXES

!     PURPOSE.
!     --------
!        WRITES YOMGFU ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRFUDM*

!     EXPLICIT ARGUMENTS :
!     --------------------
!         KNUMER : logical unit number of the file

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGFU

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!         FAIENC    (SEE MANIPULATION DE FICHIER ARPEGE)
!         EXTGPFT
!         GRNORMA

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        PHILIPPE COURTIER

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-05-23
!        FICHIERS ARPEGE (O. CLARY D'APRES WRTRA ET CPREP2) : 09/91
!        DIMENSION DE ZREAL: O.CLARY 06/92
!        Modified by C. Dreveton, 29-03-93 : solid and liquid water
!        Modififed: 93-08-18 by R. El Khatib (partial cloudiness)
!        Modified : 94-06-06 by J.L. Ricard (Cleaning LFSOIL)
!        Modififed: 95-06-02 by R. El Khatib (GRNORMA)
!        Modified : 95-10-22 by M.Hamrud (inteface block for EXTGPFT)
!        Modified : 97-02-27 by J.Ph. Piedelievre (Distributed Memory)
!        -----------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCFU   , ONLY : NFRRC    ,NFDCFU   ,LSTRD    ,LSTRC    ,
     &            LSTRT    ,LFPLC    ,LFPLS    ,LFR      ,LNEB     ,
     &            LAMIP    ,LRAYS    ,LNEBTT   ,LFSF     ,LFSOIL   ,
     &            LNEBPAR  ,LTSTRD   ,LTSTRC   ,LTSTRT   ,LTFPLC   ,
     &            LTFPLS   ,LTFR     ,LTNEB
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAL   ,NDLON    ,NFLEVG   ,
     &            NPROMA
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMCT0   , ONLY : LIOCFU   ,LRPLANE
      USE YOMPHY   , ONLY : LCONDWT  ,LNEIGE   ,LOZONE   ,LSOLV
      USE YOMSTA   , ONLY : STPRE
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR
      USE YOMIOS   , ONLY : NIOCFU   ,NPCKFCF  ,NEXPBCF
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE YOMDIF   , ONLY : CFIELD   ,CXREF
      USE YOMGC    , ONLY : GM
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL (L)
      REAL ZREALG(NDLON*(NDGLG+2))
      REAL ZREAL(NGPTOT,NFDCFU)
      REAL ZGP(NPROMA,NFDCFU)
      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ---------------------------------------------------------------

!*       1.0   PREPARATIONS
!              ------------

      IOPROC=1

! LAST LAYER PRESSURE SUPERIOR TO 850 HPA, 550 HPA
      CALL SEAPRE(85000.,INF850,STPRE,NFLEVG)
      CALL SEAPRE(55000.,INF550,STPRE,NFLEVG)
! INTERLAYER CLOSEST TO 850 HPA, 550 HPA
      INF850=INF850-1
      INF550=INF550-1

!     ---------------------------------------------------------------

!*       2.0   WRITE GRID POINT FIELDS ON *FA* FILE :
!              -------------------------------------

!*       2.0   READ THE BUFFER

      IJUMP=MIN(NGPTOT,NPROMA)
      DO JJPCT=NDGSAL,NSLBR
        IF (NSLBCT(3,JJPCT).EQ.1) THEN
          IPCT=JJPCT
          DO JKGLO=1,NGPTOT,IJUMP
            IST=1
            IEND=MIN(IJUMP,NGPTOT-JKGLO+1)
            CALL SC2RDG(IJUMP,IPCT,NFDCFU,NIOCFU,NDGSAL,
     &       GFUBUF,NLENGFUB,NSTAGFUB(IPCT)+(JKGLO-1)*NFDCFU,
     &       LIOCFU,IST,IEND,NPCKFCF,NEXPBCF,ZGP)
            DO JF=1,NFDCFU
              IST=JKGLO/IJUMP*IJUMP+1
              IEND=MIN(IST+IJUMP-1,NGPTOT)
              JROF=1
              DO J=IST,IEND
                ZREAL(J,JF)=ZGP(JROF,JF)
                JROF=JROF+1
              ENDDO
            ENDDO
          ENDDO
        ENDIF
      ENDDO

!JPH autre maniere de traiter la lecture du buffer
!JPH  IJUMP=MIN(NGPTOT,NPROMA)
!JPH  DO JF=1,NFDCFU
!JPH   II=0
!JPH   DO IST=1,NGPTOT,IJUMP
!JPH    IEND=MIN(IST+IJUMP-1,NGPTOT)
!JPH    ISKIP=IEND-IST+1
!JPH    DO J=IST,IEND
!JPH     IINDEX=II*IJUMP+(JF-1)*ISKIP+J-IST+1
!JPH     ZREAL(J,JF)=GFUBUF(IINDEX)
!JPH    ENDDO
!JPH    II=II+NFDCFU
!JPH   ENDDO
!JPH  ENDDO

      IDIMG=NDLON*(NDGLG+2)
      IFLD=0

!*       2.1   WRITE GRAVITY WAVE DRAG MOMENTUM FLUX

      IF(LSTRD) THEN
        IF(LTSTRD)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRD)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(1)='SURF'
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
! Send
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
! Receive
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(1),IJLEV,CFIELD(1),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(1),IJLEV,CFIELD(1),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRD)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(2)='SURF'
          ENDIF
          IF(LRPLANE) THEN
            DO J=1,NGPTOT
              ZREAL(J,IFLD)=ZREAL(J,IFLD)*GM(J)
            ENDDO
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(2),IJLEV,CFIELD(2),
     &       ZREALG,.FALSE.)
            IF(LRPLANE) THEN
              DO J=1,NGPTOT
                ZREAL(J,IFLD)=ZREAL(J,IFLD)*GM(J)
              ENDDO
            ENDIF
            CALL GRNORMA(CXREF(2),IJLEV,CFIELD(2),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
      ENDIF ! LSTRD

!*       2.2   WRITE CONVECTIVE  Q,CPT,MOMENTUM FLUXES
      IF(LSTRC) THEN
        IF(LTSTRC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRC)THEN
            IJLEV1=JLEV
          ELSE
            IJLEV1=INF550
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(3),IJLEV1,CFIELD(3),
     &       ZREALG,.FALSE.)
          ENDIF
          IF(LRPLANE) THEN
            DO J=1,NGPTOT
              ZREAL(J,IFLD)=ZREAL(J,IFLD)*GM(J)
            ENDDO
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            ENDIF
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL GRNORMA(CXREF(3),IJLEV,CFIELD(3),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRC)THEN
            IJLEV1=JLEV
          ELSE
            IJLEV1=INF550
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(4),IJLEV1,CFIELD(4),
     &       ZREALG,.FALSE.)
          ENDIF
          IF(LRPLANE) THEN
            DO J=1,NGPTOT
              ZREAL(J,IFLD)=ZREAL(J,IFLD)*GM(J)
            ENDDO
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            ENDIF
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL GRNORMA(CXREF(4),IJLEV,CFIELD(4),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(5),IJLEV2,CFIELD(5),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(5),IJLEV,CFIELD(5),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(6),IJLEV2,CFIELD(6),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(6),IJLEV,CFIELD(6),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
      ENDIF ! LSTRC

!*       2.3   TURBULENT   Q,CPT,MOMENTUM FLUXES
      IF(LFSF.OR.LSTRT) THEN
        IF(LTSTRT)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(7)='SURF'
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(7),IJLEV,CFIELD(7),
     &       ZREALG,.FALSE.)
          ENDIF
          IF(LRPLANE) THEN
            DO J=1,NGPTOT
              ZREAL(J,IFLD)=ZREAL(J,IFLD)*GM(J)
            ENDDO
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            ENDIF
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL GRNORMA(CXREF(7),IJLEV,CFIELD(7),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(8)='SURF'
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(8),IJLEV,CFIELD(8),
     &       ZREALG,.FALSE.)
          ENDIF
          IF(LRPLANE) THEN
            DO J=1,NGPTOT
              ZREAL(J,IFLD)=ZREAL(J,IFLD)*GM(J)
            ENDDO
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            ENDIF
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL GRNORMA(CXREF(8),IJLEV,CFIELD(8),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    

      ENDIF ! LFSF.OR.LSTRT

      IF(LSTRT) THEN
        IF(LTSTRT)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(9)='SURF'
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(9),IJLEV,CFIELD(9),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(9),IJLEV,CFIELD(9),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(10)='SURF'
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(10),IJLEV,CFIELD(10),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(10),IJLEV,CFIELD(10),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
      ENDIF ! LSTRT

!*       2.4   CONVECTIVE PRECIPITATIONS
!*       2.4.1 RAINFALL
      IF(LFPLC) THEN
        IF(LTFPLC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTFPLC)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(11)='SURF'
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(11),IJLEV,CFIELD(11),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(11),IJLEV,CFIELD(11),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
        IF(LCONDWT) THEN
          DO JLEV=0,INFLEV
            IFLD=IFLD+1
            IF(LTFPLC)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
              CXREF(44)='SURF'
            ENDIF
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
              CALL FAIENC(IREP,KNUMER,CXREF(44),IJLEV,CFIELD(44),
     &         ZREALG,.FALSE.)
              CALL GRNORMA(CXREF(44),IJLEV,CFIELD(44),
     &         ZREALG,NGPTOTG,NULOUT)
            ENDIF
          ENDDO    
        ENDIF
!*       2.4.2 SNOW
        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IFLD=IFLD+1
            IF(LTFPLC)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
              CXREF(13)='SURF'
            ENDIF
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
              CALL FAIENC(IREP,KNUMER,CXREF(13),IJLEV,CFIELD(13),
     &         ZREALG,.FALSE.)
              CALL GRNORMA(CXREF(13),IJLEV,CFIELD(13),
     &         ZREALG,NGPTOTG,NULOUT)
            ENDIF
          ENDDO    
          IF(LCONDWT) THEN
            DO JLEV=0,INFLEV
              IFLD=IFLD+1
              IF(LTFPLC)THEN
                IJLEV=JLEV
              ELSE
                IJLEV=NFLEVG
                CXREF(45)='SURF'
              ENDIF
              IF(MYPROC.NE.IOPROC) THEN
                CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &           ZREAL(:,IFLD))
              ELSE
                DO J=1,NGPTOT
                  ZREALG(J)=ZREAL(J,IFLD)
                ENDDO
              ENDIF
              IF(MYPROC.EQ.IOPROC) THEN
                CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
                CALL FAIENC(IREP,KNUMER,CXREF(45),IJLEV,CFIELD(45),
     &           ZREALG,.FALSE.)
                CALL GRNORMA(CXREF(45),IJLEV,CFIELD(45),
     &           ZREALG,NGPTOTG,NULOUT)
              ENDIF
            ENDDO    
          ENDIF
        ENDIF
      ENDIF

!*       2.5   STRATIFORM PRECIP
!*       2.5.1 RAINFALL
      IF(LFPLS) THEN
        IF(LTFPLS)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTFPLS)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
            CXREF(12)='SURF'
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(12),IJLEV,CFIELD(12),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(12),IJLEV,CFIELD(12),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
        IF(LCONDWT) THEN
          DO JLEV=0,INFLEV
            IFLD=IFLD+1
            IF(LTFPLS)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
              CXREF(46)='SURF'
            ENDIF
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
              CALL FAIENC(IREP,KNUMER,CXREF(46),IJLEV,CFIELD(46),
     &         ZREALG,.FALSE.)
              CALL GRNORMA(CXREF(46),IJLEV,CFIELD(46),
     &         ZREALG,NGPTOTG,NULOUT)
            ENDIF
          ENDDO    
        ENDIF
!*       2.5.2 SNOW
        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IFLD=IFLD+1
            IF(LTFPLS)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
              CXREF(14)='SURF'
            ENDIF
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
              CALL FAIENC(IREP,KNUMER,CXREF(14),IJLEV,CFIELD(14),
     &         ZREALG,.FALSE.)
              CALL GRNORMA(CXREF(14),IJLEV,CFIELD(14),
     &         ZREALG,NGPTOTG,NULOUT)
            ENDIF
          ENDDO    
          IF(LCONDWT) THEN
            DO JLEV=0,INFLEV
              IFLD=IFLD+1
              IF(LTFPLS)THEN
                IJLEV=JLEV
              ELSE
                IJLEV=NFLEVG
                CXREF(47)='SURF'
              ENDIF
              IF(MYPROC.NE.IOPROC) THEN
                CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &           ZREAL(:,IFLD))
              ELSE
                DO J=1,NGPTOT
                  ZREALG(J)=ZREAL(J,IFLD)
                ENDDO
              ENDIF
              IF(MYPROC.EQ.IOPROC) THEN
                CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
                CALL FAIENC(IREP,KNUMER,CXREF(47),IJLEV,CFIELD(47),
     &           ZREALG,.FALSE.)
                CALL GRNORMA(CXREF(47),IJLEV,CFIELD(47),
     &           ZREALG,NGPTOTG,NULOUT)
              ENDIF
            ENDDO    
          ENDIF
        ENDIF
      ENDIF

!*       2.6   RADIATION FLUXES
      IF(LFR) THEN
        IF(LTFR)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTFR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
            IF(IJLEV.EQ.0)      CXREF(15)='SOMM'
            IF(IJLEV.EQ.NFLEVG) CXREF(15)='SURF'
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(15),IJLEV,CFIELD(15),
     &      ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(15),IJLEV,CFIELD(15),
     &      ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTFR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
            IF(IJLEV.EQ.0)      CXREF(16)='SOMM'
            IF(IJLEV.EQ.NFLEVG) CXREF(16)='SURF'
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(16),IJLEV,CFIELD(16),
     &      ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(16),IJLEV,CFIELD(16),
     &      ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
      ENDIF

!*       2.7   CLOUDINESS
      IF(LNEB) THEN
        IF(LTNEB)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        DO JLEV=1,INFLEV
          IFLD=IFLD+1
          IF(LTNEB)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=INF550
          ENDIF
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(17),IJLEV,CFIELD(17),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(17),IJLEV,CFIELD(17),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO    
      ENDIF
      IJLEV=0
      IF(LNEBTT)THEN
        IFLD=IFLD+1
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J)=ZREAL(J,IFLD)
          ENDDO
        ENDIF
        IF(MYPROC.EQ.IOPROC) THEN
          CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
          CALL FAIENC(IREP,KNUMER,CXREF(18),IJLEV,CFIELD(18),
     &     ZREALG,.FALSE.)
          CALL GRNORMA(CXREF(18),IJLEV,CFIELD(18),
     &     ZREALG,NGPTOTG,NULOUT)
        ENDIF
      ENDIF
      IF(LFSF)THEN
        DO JNUM=34,37
          IFLD=IFLD+1
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF
      IF(LFSOIL) THEN
        DO JNUM=90,94
          IFLD=IFLD+1
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        IF(LSOLV) THEN
          DO JNUM=95,97
            IFLD=IFLD+1
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
              CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &         ZREALG,.FALSE.)
              CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &         ZREALG,NGPTOTG,NULOUT)
            ENDIF
          ENDDO
        ENDIF
      ENDIF

      IF(LFSF.OR.LAMIP)THEN
        JNUM=25
        IFLD=IFLD+1
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J)=ZREAL(J,IFLD)
          ENDDO
        ENDIF
        IF(MYPROC.EQ.IOPROC) THEN
          CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
          CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &     ZREALG,.FALSE.)
          CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &     ZREALG,NGPTOTG,NULOUT)
        ENDIF
      ENDIF
!*       2.8   AMIP OUTPUT
      IF(LAMIP) THEN
        DO JNUM=19,21
          IFLD=IFLD+1
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        IF(LOZONE) THEN
          JNUM=22      
          IFLD=IFLD+1
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDIF
        DO JNUM=23,24
          IFLD=IFLD+1
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JNUM=26,27
          IFLD=IFLD+1
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JNUM=38,39
          IFLD=IFLD+1
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF
      IF(NFRRC.NE.0) THEN
        DO JNUM=28,29
          DO JLEV=0,NFLEVG,NFLEVG
            IJLEV=JLEV
            IFLD=IFLD+1
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
              CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &        ZREALG,.FALSE.)
              CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &        ZREALG,NGPTOTG,NULOUT)
            ENDIF
          ENDDO
        ENDDO
      ENDIF
      IJLEV=0
      IF(LRAYS) THEN
        DO JNUM=30,33
          IFLD=IFLD+1
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF
      IF(LNEBPAR) THEN
        DO JNUM=40,43
          IFLD=IFLD+1
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
          IF(MYPROC.EQ.IOPROC) THEN
            CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,KNUMER,CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JNUM),IJLEV,CFIELD(JNUM),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

      CALL FLUSH(NULOUT)

!     ----------------------------------------------------------------

      RETURN
      END SUBROUTINE WRFUDM
