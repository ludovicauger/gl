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
      USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD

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
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of the last argument (.FALSE.) in 'CALL DIWRGRID'.
!-----------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
!     * Remark: the actual useful dimension for ZREALG is NGPTOTG.
!       Dimension NDLON*(NDGLG+2) is kept for consistency with DIWRGRID.
      REAL ZREALG(NDLON*(NDGLG+2),NFDXFU)
      REAL ZREAL(NGPTOT,NFDXFU)
      REAL ZGP(NPROMA,NFDXFU)
      CHARACTER*16 CLPARA(MAXFIELD)
      CHARACTER*8  CLTYP(MAXFIELD)
      INTEGER      ILEV(MAXFIELD)
      REAL ZVALCO(2+NDLON*(NDGLG+2),NFDXFU)
      REAL ZZVALCO(NDLON*(NDGLG+2)+2)
      CHARACTER CLNOMA*(16) (NFDXFU)
      CHARACTER CLLNOM*(16)
      INTEGER ILNOMA (NFDXFU)
      INTEGER ILONGD (NFDXFU)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

!     -------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      CLNOMA=""
      ZVALCO=0.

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
     &       XFUBUF,NLENXFUB,NSTAXFUB(IPCT),JKGLO,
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
      IFLDM=0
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
          IFLDM=IFLDM+1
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(51)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(51)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IFLDM=IFLDM+1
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(52)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(52)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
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
          IFLDM=IFLDM+1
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(53)
          ILEV(IFLD)=IJLEV1
          CLPARA(IFLD)=CFIELD(53)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IFLDM=IFLDM+1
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(54)
          ILEV(IFLD)=IJLEV1
          CLPARA(IFLD)=CFIELD(54)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IF(LTXTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(55)
          ILEV(IFLD)=IJLEV2
          CLPARA(IFLD)=CFIELD(55)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IF(LTXTRC)THEN
            IJLEV2=JLEV
          ELSE
            IJLEV2=INF850
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(56)
          ILEV(IFLD)=IJLEV2
          CLPARA(IFLD)=CFIELD(56)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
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
          IFLDM=IFLDM+1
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(57)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(57)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IFLDM=IFLDM+1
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
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(58)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(58)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(59)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(59)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IF(LTXTRT)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(60)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(60)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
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
          IFLDM=IFLDM+1
          IF(LTXPLC)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(61)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(61)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO

        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IFLD=IFLD+1
          IFLDM=IFLDM+1
            IF(LTXPLC)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            IOPROC=NAGDIO(1,IFLD)
            CLTYP(IFLD)=CXREF(63)
            ILEV(IFLD)=IJLEV
            CLPARA(IFLD)=CFIELD(63)
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFLD)=ZREAL(J,IFLDM)
              ENDDO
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
          IFLDM=IFLDM+1
          IF(LTXPLS)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(62)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(62)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO

        IF(LNEIGE) THEN
          DO JLEV=0,INFLEV
            IFLD=IFLD+1
            IFLDM=IFLDM+1
            IF(LTXPLS)THEN
              IJLEV=JLEV
            ELSE
              IJLEV=NFLEVG
            ENDIF
            IOPROC=NAGDIO(1,IFLD)
            CLTYP(IFLD)=CXREF(64)
            ILEV(IFLD)=IJLEV
            CLPARA(IFLD)=CFIELD(64)
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFLD)=ZREAL(J,IFLDM)
              ENDDO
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
          IFLDM=IFLDM+1
          IF(LTXR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(65)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(65)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JLEV=0,INFLEV
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IF(LTXR)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=NFLEVG*JLEV
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(66)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(66)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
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
          IFLDM=IFLDM+1
          IF(LTXNEB)THEN
            IJLEV=JLEV
          ELSE
            IJLEV=INF550
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(67)
          ILEV(IFLD)=IJLEV
          CLPARA(IFLD)=CFIELD(67)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
      ENDIF

      IF(LXNEBTT) THEN
        IFLD=IFLD+1
        IFLDM=IFLDM+1
        IOPROC=NAGDIO(1,IFLD)
        CLTYP(IFLD)=CXREF(68)
        ILEV(IFLD)=0
        CLPARA(IFLD)=CFIELD(68)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
        ELSE
          DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
          ENDDO
        ENDIF
      ENDIF

!*       3.8   OTHER OUTPUT
      IF(LXSF  ) THEN
        DO JART=69,70
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JART)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JART)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
      ENDIF

      IF(LXRES ) THEN
        DO JART=71,73
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JART)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JART)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
      ENDIF

      IF(LXCLS ) THEN
        IFLD=IFLD+1
        IFLDM=IFLDM+1
        IF (LRPLANE) THEN
          DO J=1,NGPTOT
            ZREAL(J,IFLD)=ZREAL(J,IFLD)*GM(J)
          ENDDO
        ENDIF
        IOPROC=NAGDIO(1,IFLD)
        CLTYP(IFLD)=CXREF(74)
        ILEV(IFLD)=0
        CLPARA(IFLD)=CFIELD(74)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J,IFLD)=ZREAL(J,IFLDM)
          ENDDO
        ENDIF
        DO JART=75,78
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JART)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JART)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JART=84,85
          IFLDM=IFLDM+1
          IF (NSTEP.GT.0) THEN
            IFLD=IFLD+1
            IOPROC=NAGDIO(1,IFLD)
            CLTYP(IFLD)=CXREF(JART)
            ILEV(IFLD)=0
            CLPARA(IFLD)=CFIELD(JART)
            IF(MYPROC.NE.IOPROC) THEN
              CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
            ELSE
              DO J=1,NGPTOT
                ZREALG(J,IFLD)=ZREAL(J,IFLDM)
              ENDDO
            ENDIF
          ENDIF
        ENDDO
      ENDIF

      IF(LXBAS ) THEN
        IFLD=IFLD+1
        IFLDM=IFLDM+1
        IOPROC=NAGDIO(1,IFLD)
        CLTYP(IFLD)=CXREF(79)
        ILEV(IFLD)=0
        CLPARA(IFLD)=CFIELD(79)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J,IFLD)=ZREAL(J,IFLDM)
          ENDDO
        ENDIF
        DO JART=80,81
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IF (LRPLANE) THEN
            DO J=1,NGPTOT
              ZREAL(J,IFLD)=ZREAL(J,IFLD)*GM(J)
            ENDDO
          ENDIF
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JART)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JART)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
        DO JART=82,83
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JART)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JART)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
      ENDIF
      IF(LXNEBPA) THEN
        DO JART=86,89
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JART)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JART)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
      ENDIF

      IF(LXSOIL) THEN
        DO JART=100,105
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JART)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JART)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
      ENDIF
      IF(LXSOIL.AND.LSOLV) THEN
        DO JART=106,108
          IFLD=IFLD+1
          IFLDM=IFLDM+1
          IOPROC=NAGDIO(1,IFLD)
          CLTYP(IFLD)=CXREF(JART)
          ILEV(IFLD)=0
          CLPARA(IFLD)=CFIELD(JART)
          IF(MYPROC.NE.IOPROC) THEN
            CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,ZREAL(1,IFLDM))
          ELSE
            DO J=1,NGPTOT
              ZREALG(J,IFLD)=ZREAL(J,IFLDM)
            ENDDO
          ENDIF
        ENDDO
      ENDIF

      NBXFU=IFLD

!     ------------------------------------------------------------------

      DO IFLD=1,NBXFU
        IF (NAGDIO(1,IFLD).EQ.MYPROC) THEN
           IOPROC=NAGDIO(1,IFLD)
           CALL DIWRGRID(IOPROC,IFLD,1,IDIMG,ZREALG(1,IFLD))
           CALL FACOND (IREP,KNUMER,CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),
     &                 ZREALG(1,IFLD),.FALSE.,CLNOMA(IFLD),ILNOMA(IFLD),
     &                 ZVALCO(1,IFLD),ILONGD(IFLD))
           IF (MYPROC.NE.1)
     &     CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),
     &                  ILONGD(IFLD),ILONGD(IFLD),IFLD+1000)
            CALL GRNORMA(CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),
     &       ZREALG(1,IFLD),NGPTOTG,NULOUT)
        ENDIF
      ENDDO

      JDIM=2+NDLON*(NDGLG+2)
      IF (MYPROC.EQ.1) THEN
        DO IFL=1,NBXFU
          IF (NAGDIO(1,IFL).NE.1)
     &    CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),
     &                  ILONGD(IFL),JDIM,IFL+1000)
          CLLNOM=CLNOMA(IFL)
          ZZVALCO=0.
          ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
          CALL FAISAN (IREP,KNUMER,CLLNOM(1:ILNOMA(IFL)),
     &                 ZZVALCO,ILONGD(IFL))
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE WRXFUDM
