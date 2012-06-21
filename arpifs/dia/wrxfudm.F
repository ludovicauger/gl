      SUBROUTINE WRXFUDM(KNUMER)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMXFU   , ONLY : NFDXFU   ,LXTRD    ,LXTRC    ,LXTRT    ,
     &            LXPLC    ,LXPLS    ,LXR      ,LXNEB    ,LXNEBTT  ,
     &            LXNEBPA  ,LXSF     ,LXRES    ,LXCLS    ,LXBAS    ,
     &            LXSOIL   ,LTXTRD   ,LTXTRC   ,LTXTRT   ,LTXPLC   ,
     &            LTXPLS   ,LTXR     ,LTXNEB
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAL   ,NDLON    ,NFLEVG   ,
     &            NPROMA
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMCT0   , ONLY : LIOXFU   ,LRPLANE
      USE YOMCT3   , ONLY : NSTEP
      USE YOMPHY   , ONLY : LNEIGE   ,LSOLV
      USE YOMDIF   , ONLY : CFIELD   ,CXREF
      USE YOMSTA   , ONLY : STPRE
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR
      USE YOMIOS   , ONLY : NIOXFU   ,NPCKFXF  ,NEXPBXF
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE YOMGC    , ONLY : GM
      USE YOMMP    , ONLY : MYPROC

#ifdef doc

!**** * WRXFUDM  * - ROUTINE TO EXTRAXCT AND WRITE INSTANTANEOUS FLUXES

!     PURPOSE.
!     --------
!        WRITES YOMYFU ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRXFUDM*

!     EXPLICIT ARGUMENTS :
!     --------------------
!         KNUMER : logical unit number of the file


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMYFU

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!         FAIENC    (SEE MANIPULATION DE FICHIER ARPEGE)
!         EXTGPFT

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        O.CLARY

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 06/92
!        Modified : 18/08/93 R. El Khatib (PBL temperature extrema)
!        Modified : 07/10/94 EB and DG (surface fluxes)
!        Modififed: 95-06-02 by R. El Khatib (GRNORM)
!        Modified : 95-10-22 by M.Hamrud (interface block for EXTGPFT)
!        Modified : 97-03-13 by JPh. Piedelievre (Distributed Memory)
!-----------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL ZREALG(NDLON*(NDGLG+2))
      REAL ZREAL(NGPTOT,NFDXFU)
      REAL ZGP(NPROMA,NFDXFU)
      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

!     -------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      IOPROC=1


! LAST LAYER PRESSURE SUPERIOR TO 850 HPA, 550 HPA
      CALL SEAPRE(85000.,INF850,STPRE,NFLEVG)
      CALL SEAPRE(55000.,INF550,STPRE,NFLEVG)
! INTERLAYER CLOSEST TO 850 HPA, 550 HPA
      INF850=INF850-1
      INF550=INF550-1

!*       2.0   READ THE BUFFER

      IJUMP=MIN(NGPTOT,NPROMA)
      DO JJPCT=NDGSAL,NSLBR
        IF (NSLBCT(3,JJPCT).EQ.1) THEN
          IPCT=JJPCT
          DO JKGLO=1,NGPTOT,IJUMP
            IST=1
            IEND=MIN(IJUMP,NGPTOT-JKGLO+1)
            CALL SC2RDG(IJUMP,IPCT,NFDXFU,NIOXFU,NDGSAL,
     &       XFUBUF,NLENXFUB,NSTAXFUB(IPCT)+(JKGLO-1)*NFDXFU,
     &       LIOXFU,IST,IEND,NPCKFXF,NEXPBXF,ZGP)
            DO JF=1,NFDXFU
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

      IDIMG=NDLON*(NDGLG+2)
      IFLD=0
!     ---------------------------------------------------------------

!*       3.0   WRITE GRID POINT FIELDS ON *FA* FILE :
!              -------------------------------------

!*       3.1   WRITE GRAVITY WAVE DRAG MOMENTUM FLUX

      IF(LXTRD) THEN
        IF(LTXTRD)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRD)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IF (LRPLANE) THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(51),IJLEV,CFIELD(51),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(51),IJLEV,CFIELD(51),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRD)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IF (LRPLANE) THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(52),IJLEV,CFIELD(52),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(52),IJLEV,CFIELD(52),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

!*       3.2   WRITE CONVECTIVE  Q,CPT,MOMENTUM FLUXES
      IF(LXTRC) THEN
        IF(LTXTRC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRC)THEN
            IJLEV1=JLEV
          ELSE
            IJLEV1=INF550
          ENDIF
          IF (LRPLANE) THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(53),IJLEV1,CFIELD(53),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(53),IJLEV,CFIELD(53),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRC)THEN
            IJLEV1=JLEV
          ELSE
            IJLEV1=INF550
          ENDIF
          IF (LRPLANE) THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(54),IJLEV1,CFIELD(54),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(54),IJLEV1,CFIELD(54),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRC)THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(55),IJLEV2,CFIELD(55),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(55),IJLEV2,CFIELD(55),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRC)THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(56),IJLEV2,CFIELD(56),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(56),IJLEV2,CFIELD(56),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

!*       3.3   TURBULENT   Q,CPT,MOMENTUM FLUXES
      IF(LXTRT) THEN
        IF(LTXTRT)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IF (LRPLANE) THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(57),IJLEV,CFIELD(57),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(57),IJLEV,CFIELD(57),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IF (LRPLANE) THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(58),IJLEV,CFIELD(58),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(58),IJLEV,CFIELD(58),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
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
            CALL FAIENC(IREP,KNUMER,CXREF(59),IJLEV,CFIELD(59),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(59),IJLEV,CFIELD(59),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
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
            CALL FAIENC(IREP,KNUMER,CXREF(60),IJLEV,CFIELD(60),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(60),IJLEV,CFIELD(60),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

!*       3.4   CONVECTIVE PRECIP
      IF(LXPLC) THEN
        IF(LTXPLC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXPLC)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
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
            CALL FAIENC(IREP,KNUMER,CXREF(61),IJLEV,CFIELD(61),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(61),IJLEV,CFIELD(61),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO

        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IFLD=IFLD+1
            IF(LTXPLC)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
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
              CALL FAIENC(IREP,KNUMER,CXREF(63),IJLEV,CFIELD(63),
     &         ZREALG,.FALSE.)
              CALL GRNORMA(CXREF(63),IJLEV,CFIELD(63),
     &         ZREALG,NGPTOTG,NULOUT)
            ENDIF
          ENDDO
        ENDIF
      ENDIF

!*       3.5   STRATIFORM PRECIP
      IF(LXPLS) THEN
        IF(LTXPLS)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXPLS)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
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
            CALL FAIENC(IREP,KNUMER,CXREF(62),IJLEV,CFIELD(62),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(62),IJLEV,CFIELD(62),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO

        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IFLD=IFLD+1
            IF(LTXPLS)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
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
              CALL FAIENC(IREP,KNUMER,CXREF(64),IJLEV,CFIELD(64),
     &         ZREALG,.FALSE.)
              CALL GRNORMA(CXREF(64),IJLEV,CFIELD(64),
     &         ZREALG,NGPTOTG,NULOUT)
            ENDIF
          ENDDO
        ENDIF
      ENDIF

!*       3.6   RADIATION FLUXES
      IF(LXR) THEN
        IF(LTXR)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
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
            CALL FAIENC(IREP,KNUMER,CXREF(65),IJLEV,CFIELD(65),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(65),IJLEV,CFIELD(65),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IF(LTXR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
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
            CALL FAIENC(IREP,KNUMER,CXREF(66),IJLEV,CFIELD(66),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(66),IJLEV,CFIELD(66),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

!*       3.7   CLOUDINESS
      IF(LXNEB) THEN
        IF(LTXNEB)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        DO JLEV=1,INFLEV
          IFLD=IFLD+1
          IF(LTXNEB)THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(67),IJLEV,CFIELD(67),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(67),IJLEV,CFIELD(67),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

      IF(LXNEBTT) THEN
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
          CALL FAIENC(IREP,KNUMER,CXREF(68),0,CFIELD(68),
     &     ZREALG,.FALSE.)
          CALL GRNORMA(CXREF(68),0,CFIELD(68),
     &     ZREALG,NGPTOTG,NULOUT)
        ENDIF
      ENDIF

!*       3.8   OTHER OUTPUT
      IF(LXSF  ) THEN
        DO JART=69,70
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
            CALL FAIENC(IREP,KNUMER,CXREF(JART),0,CFIELD(JART),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JART),0,CFIELD(JART),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

      IF(LXRES ) THEN
        DO JART=71,73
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
            CALL FAIENC(IREP,KNUMER,CXREF(JART),0,CFIELD(JART),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JART),0,CFIELD(JART),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

      IF(LXCLS ) THEN
        IFLD=IFLD+1
        IF (LRPLANE) THEN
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
          CALL FAIENC(IREP,KNUMER,CXREF(74),0,CFIELD(74),
     &     ZREALG,.FALSE.)
          CALL GRNORMA(CXREF(74),0,CFIELD(74),
     &     ZREALG,NGPTOTG,NULOUT)
        ENDIF
        DO JART=75,78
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
            CALL FAIENC(IREP,KNUMER,CXREF(JART),0,CFIELD(JART),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JART),0,CFIELD(JART),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JART=84,85
          IFLD=IFLD+1
          IF (NSTEP.GT.0) THEN
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,0,NGPTOT,ZREAL(:,IFLD))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J)=ZREAL(J,IFLD)
              ENDDO
            ENDIF
            IF(MYPROC.EQ.IOPROC) THEN
              CALL DIWRGRID_C(IOPROC,IFLD,1,IDIMG,ZREALG)
              CALL FAIENC(IREP,KNUMER,CXREF(JART),0,CFIELD(JART),
     &        ZREALG,.FALSE.)
              CALL GRNORMA(CXREF(JART),0,CFIELD(JART),
     &        ZREALG,NGPTOTG,NULOUT)
            ENDIF
          ENDIF
        ENDDO
      ENDIF

      IF(LXBAS ) THEN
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
          CALL FAIENC(IREP,KNUMER,CXREF(79),0,CFIELD(79),
     &     ZREALG,.FALSE.)
          CALL GRNORMA(CXREF(79),0,CFIELD(79),
     &     ZREALG,NGPTOTG,NULOUT)
        ENDIF
        DO JART=80,81
          IFLD=IFLD+1
          IF (LRPLANE) THEN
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
            CALL FAIENC(IREP,KNUMER,CXREF(JART),0,CFIELD(JART),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JART),0,CFIELD(JART),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
        DO JART=82,83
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
            CALL FAIENC(IREP,KNUMER,CXREF(JART),0,CFIELD(JART),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JART),0,CFIELD(JART),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF
      IF(LXNEBPA) THEN
        DO JART=86,89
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
            CALL FAIENC(IREP,KNUMER,CXREF(JART),0,CFIELD(JART),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JART),0,CFIELD(JART),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

      IF(LXSOIL) THEN
        DO JART=100,105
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
            CALL FAIENC(IREP,KNUMER,CXREF(JART),0,CFIELD(JART),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JART),0,CFIELD(JART),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF
      IF(LXSOIL.AND.LSOLV) THEN
        DO JART=106,108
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
            CALL FAIENC(IREP,KNUMER,CXREF(JART),0,CFIELD(JART),
     &       ZREALG,.FALSE.)
            CALL GRNORMA(CXREF(JART),0,CFIELD(JART),
     &       ZREALG,NGPTOTG,NULOUT)
          ENDIF
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      CALL FLUSH(NULOUT)

      RETURN
      END SUBROUTINE WRXFUDM
