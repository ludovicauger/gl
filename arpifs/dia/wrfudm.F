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
      USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD

      IMPLICIT LOGICAL (L)
      REAL ZREALG(NDLON*(NDGLG+2),NFDCFU)
      REAL ZREAL(NGPTOT,NFDCFU)
      REAL ZGP(NPROMA,NFDCFU)
      REAL ZGMG(NGPTOTG)
      CHARACTER*16 CLPARA(MAXFIELD)
      CHARACTER*8  CLTYP(MAXFIELD)
      INTEGER      ILEV(MAXFIELD)
      REAL ZVALCO(2+NDLON*(NDGLG+2),NFDCFU)
      REAL ZZVALCO(2+NDLON*(NDGLG+2))
      CHARACTER CLNOMA*(16) (NFDCFU)
      CHARACTER CLLNOM*(16)
      INTEGER ILNOMA (NFDCFU)
      INTEGER ILONGD (NFDCFU)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ---------------------------------------------------------------

!*       1.0   PREPARATIONS
!              ------------

      CLNOMA=""
      ZVALCO=0.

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
     &       GFUBUF,NLENGFUB,NSTAGFUB(IPCT),JKGLO,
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(1)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(1)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(2)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(2)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(3)
          ILEV(IFLD)=IJLEV1
          CLPARA(IFLD)=CFIELD(3)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO    
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRC)THEN
            IJLEV1=JLEV
          ELSE
            IJLEV1=INF550
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(4)
          ILEV(IFLD)=IJLEV1
          CLPARA(IFLD)=CFIELD(4)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO    

        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(5)
          ILEV(IFLD)=IJLEV2
          CLPARA(IFLD)=CFIELD(5)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO    

        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTSTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(6)
          ILEV(IFLD)=IJLEV2
          CLPARA(IFLD)=CFIELD(6)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO    
      ENDIF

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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(7)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(7)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(8)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(8)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(9)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(9)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(10)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(10)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(11)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(11)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
            IOPROC=NAGDIO(1,IFLD)
            CLTYP(IFLD)=CXREF(44)
            ILEV(IFLD)=IJLEV
            CLPARA(IFLD)=CFIELD(44)
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(1,IFLD),.FALSE.)
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFLD)=ZREAL(J,IFLD)
              ENDDO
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
            IOPROC=NAGDIO(1,IFLD)
            CLTYP(IFLD)=CXREF(13)
            ILEV(IFLD)=IJLEV
            CLPARA(IFLD)=CFIELD(13)
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(1,IFLD),.FALSE.)
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFLD)=ZREAL(J,IFLD)
              ENDDO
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
              IOPROC=NAGDIO(1,IFLD)
              CLTYP(IFLD)=CXREF(45)
              ILEV(IFLD)=IJLEV
              CLPARA(IFLD)=CFIELD(45)
              IF(MYPROC.NE.IOPROC) THEN
                CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,
     &           ZREAL(1,IFLD),.FALSE.)
              ELSE
                DO J=1,NGPTOT
                  ZREALG(J,IFLD)=ZREAL(J,IFLD)
                ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(12)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(12)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
            IOPROC=NAGDIO(1,IFLD)
            CLTYP(IFLD)=CXREF(46)
            ILEV(IFLD)=IJLEV
            CLPARA(IFLD)=CFIELD(46)
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(1,IFLD),.FALSE.)
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFLD)=ZREAL(J,IFLD)
              ENDDO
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
            IOPROC=NAGDIO(1,IFLD)
            CLTYP(IFLD)=CXREF(14)
            ILEV(IFLD)=IJLEV
            CLPARA(IFLD)=CFIELD(14)
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(1,IFLD),.FALSE.)
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFLD)=ZREAL(J,IFLD)
              ENDDO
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
              IOPROC=NAGDIO(1,IFLD)
              CLTYP(IFLD)=CXREF(47)
              ILEV(IFLD)=IJLEV
              CLPARA(IFLD)=CFIELD(47)
              IF(MYPROC.NE.IOPROC) THEN
                CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,
     &           ZREAL(1,IFLD),.FALSE.)
              ELSE
                DO J=1,NGPTOT
                  ZREALG(J,IFLD)=ZREAL(J,IFLD)
                ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(15)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(15)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(16)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(16)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(17)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(17)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO    
      ENDIF
      IJLEV=0
      IF(LNEBTT)THEN
        IFLD=IFLD+1
        IOPROC=NAGDIO(1,IFLD)
        CLTYP(IFLD)=CXREF(18)
        ILEV(IFLD)=0
        CLPARA(IFLD)=CFIELD(18)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
        ELSE
          DO J=1,NGPTOT
            ZREALG(J,IFLD)=ZREAL(J,IFLD)
          ENDDO
        ENDIF
      ENDIF
      IF(LFSF)THEN
        DO JNUM=34,37
          IFLD=IFLD+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JNUM)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JNUM)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO
      ENDIF
      IF(LFSOIL) THEN
        DO JNUM=90,94
          IFLD=IFLD+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JNUM)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JNUM)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO
        IF(LSOLV) THEN
          DO JNUM=95,97
            IFLD=IFLD+1
            IOPROC=NAGDIO(1,IFLD)
            CLTYP(IFLD)=CXREF(JNUM)
            ILEV(IFLD)=0
            CLPARA(IFLD)=CFIELD(JNUM)
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,
     &         ZREAL(1,IFLD),.FALSE.)
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFLD)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
          ENDDO
        ENDIF
      ENDIF

      IF(LFSF.OR.LAMIP)THEN
        JNUM=25
        IFLD=IFLD+1
        IOPROC=NAGDIO(1,IFLD)
        CLTYP(IFLD)=CXREF(JNUM)
        ILEV(IFLD)=0
        CLPARA(IFLD)=CFIELD(JNUM)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
        ELSE
          DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
          ENDDO
        ENDIF
      ENDIF
!*       2.8   AMIP OUTPUT
      IF(LAMIP) THEN
        DO JNUM=19,21
          IFLD=IFLD+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JNUM)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JNUM)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO
        IF(LOZONE) THEN
          JNUM=22      
          IFLD=IFLD+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(22)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(22)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDIF
        DO JNUM=23,24
          IFLD=IFLD+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JNUM)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JNUM)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO
        DO JNUM=26,27
          IFLD=IFLD+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JNUM)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JNUM)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO
        DO JNUM=38,39
          IFLD=IFLD+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JNUM)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JNUM)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO
      ENDIF
      IF(NFRRC.NE.0) THEN
        DO JNUM=28,29
          DO JLEV=0,NFLEVG,NFLEVG
            IJLEV=JLEV
            IFLD=IFLD+1
            IOPROC=NAGDIO(1,IFLD)
            CLTYP(IFLD)=CXREF(JNUM)
            ILEV(IFLD)=JLEV
            CLPARA(IFLD)=CFIELD(JNUM)
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
            ELSE
              DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF
      IJLEV=0
      IF(LRAYS) THEN
        DO JNUM=30,33
          IFLD=IFLD+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JNUM)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JNUM)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO
      ENDIF
      IF(LNEBPAR) THEN
        DO JNUM=40,43
          IFLD=IFLD+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JNUM)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JNUM)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLD),.FALSE.)
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLD)
            ENDDO
          ENDIF
        ENDDO
      ENDIF

      NBCFU=IFLD

!     ------------------------------------------------------------------
!      NEED GM global for LRPLANE
      IF (LRPLANE) THEN
        IOPROC=NAGDIO(1,IFLD+1)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD+1,0,NGPTOT,GM,.TRUE.)
        ELSE
          DO J=1,NGPTOT
            ZGMG(J)=GM(J)
          ENDDO
          CALL DIWRGRID(IOPROC,IFLD+1,1,NGPTOTG,ZGMG,.TRUE.)
        ENDIF
      ENDIF


      DO IFLD=1,NBCFU
        IF (NAGDIO(1,IFLD).EQ.MYPROC) THEN
           IOPROC=NAGDIO(1,IFLD)
           CALL DIWRGRID(IOPROC,IFLD,1,IDIMG,ZREALG(1,IFLD),.FALSE.)
           CALL FACOND (IREP,KNUMER,CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),
     &                 ZREALG(1,IFLD),.FALSE.,CLNOMA(IFLD),ILNOMA(IFLD),
     &                 ZVALCO(1,IFLD),ILONGD(IFLD))
           IF (MYPROC.NE.1)
     &     CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),
     &                  ILONGD(IFLD),ILONGD(IFLD),IFLD+2000)
           IF (LRPLANE) THEN
             IF (CLPARA(IFLD).EQ.CFIELD(2).OR.CLPARA(IFLD).EQ.CFIELD(3).
     &        OR.CLPARA(IFLD).EQ.CFIELD(4).OR.CLPARA(IFLD).EQ.CFIELD(7).
     &        OR.CLPARA(IFLD).EQ.CFIELD(8)) THEN
                ZREALG(1:NGPTOTG,IFLD)= ZREALG(1:NGPTOTG,IFLD)
     &                                  *ZGMG(1:NGPTOTG)
                CALL GRNORMA(CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),
     &          ZREALG(1,IFLD),NGPTOTG,NULOUT)
             ENDIF
           ELSE
               CALL GRNORMA(CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),
     &         ZREALG(1,IFLD),NGPTOTG,NULOUT)
           ENDIF
        ENDIF
      ENDDO

      JDIM=2+NDLON*(NDGLG+2)
      IF (MYPROC.EQ.1) THEN
        DO IFL=1,NBCFU
          IF (NAGDIO(1,IFL).NE.1)
     &    CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),
     &                  ILONGD(IFL),JDIM,IFL+2000)
          CLLNOM=CLNOMA(IFL)
          ZZVALCO=0.
          ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
          CALL FAISAN (IREP,KNUMER,CLLNOM(1:ILNOMA(IFL)),
     &                 ZZVALCO,ILONGD(IFL))
        ENDDO
      ENDIF

!     ----------------------------------------------------------------

      RETURN
      END SUBROUTINE WRFUDM
