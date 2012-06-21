      SUBROUTINE SUGRXFUDM(KFILE)

!**** *SUGRXFUDM*  - Initialize the instantaneous fluxes from *FA*

!     Purpose.
!     --------
!           Initialize the instantaneous fluxes fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRXFUDM(....*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------   

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!            OPENFA
!            DISGRID             


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!       R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 97-12-05
!        Modified : 98-01-05 D. Giard (soil fluxes)
!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LRPLANE  ,LIOXFU
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD
      USE YOMMP    , ONLY : MYPROC   ,NSTRIN
      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NDGSA
      USE YOMXFU   , ONLY : LXTRD    ,LXTRC    ,LTXNEB   ,LXRES    ,
     &            LXTRT    ,LXPLC    ,LXPLS    ,LXR      ,LXNEB    ,
     &            LXNEBTT  ,LXNEBPA  ,LTXTRD   ,LTXTRC   ,LXCLS    ,
     &            LTXTRT   ,LTXPLC   ,LTXPLS   ,LTXR     ,LXSF     ,
     &            LXBAS    ,LXSOIL   ,NFDXFU  
      USE YOMPHY   , ONLY : LNEIGE   ,LSOLV 
      USE YOMDIF   , ONLY : CFIELD   ,CXREF
      USE YOMIOS   , ONLY : NIOXFU   ,NBLIOXF  ,NIOBFXF  ,NPCKFXF  ,
     &            NEXPBXF
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NLATPBF  ,NSLBR
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE YOMGC    , ONLY : GM
      USE YOMSTA   , ONLY : STPRE


      INTEGER, INTENT(IN) :: KFILE


      INTEGER IDATEF(11), IFLD(MAXFIELD), IFLDPT(NFDXFU)
      REAL ZFIELDBUF(NGPTOTG),ZFIELD(NGPTOT,NFDXFU),ZXFU(NPROMA,NFDXFU) 
      REAL Z1SGM(NGPTOT)
      LOGICAL LLALL, LLVECTOR(NFDXFU)

      INTERFACE
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*    1.    PREPARATIONS
!           ------------

!     Last pressure layers below 850 HPA/550 HPA
      CALL SEAPRE(85000.,INF850,STPRE,NFLEVG)
      CALL SEAPRE(55000.,INF550,STPRE,NFLEVG)
!     Interlayer nearest to 850 HPA/550 HPA
      INF850=INF850-1
      INF550=INF550-1

      INUM=0
      IFIELD=0
      IFLD(:)=-999
      LLVECTOR(:)=.FALSE.

      CALL SUARPIO(1)


!*    2.    OPEN AND CHECK FILE.
!           --------------------

      IF (MYPROC.LE.NSTRIN) THEN
        IF (KFILE.EQ.7) THEN
          IFILE=40
        ELSE
          IFILE=KFILE
        ENDIF
        CALL OPENFA(IFILE,IUNTIN,IDEB,IFIN,INDEX,IDATEF)
      ENDIF


!     3.    READ & SEND FIELDS
!           ------------------


!*    3.1   GRAVITY WAVE DRAG MOMENTUM FLUX

      IF(LXTRD) THEN
        ISTLOOP=51
        IENDLOOP=52
        IF(LTXTRD)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=.TRUE.
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
              LLVECTOR(IFIELD)=.TRUE.
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.2   CONVECTIVE Q & CPT MOMENTUM FLUXES

      IF(LXTRC) THEN
        ISTLOOP=53
        IENDLOOP=56
        IF(LTXTRC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=LTXTRC
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP
          IF (JV.EQ.3.OR.JV.EQ.4) THEN
            ILVBOT=INF550
          ELSE
            ILVBOT=INF850
          ENDIF	    	               
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
              IF (JV.EQ.53.OR.JV.EQ.54) THEN
                LLVECTOR(IFIELD)=.TRUE.
              ENDIF
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.3   TURBULENT Q & CPT  MOMENTUM FLUXES

      IF(LXTRT) THEN
        ISTLOOP=57
        IENDLOOP=60
        IF(LTXTRT)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=.TRUE.
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
              IF (JV.EQ.57.OR.JV.EQ.58) THEN
                LLVECTOR(IFIELD)=.TRUE.
              ENDIF
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.4   CONVECTIVE PRECIPITATIONS

      IF (LXPLC) THEN
        ISTLOOP=61
        IF (LNEIGE) THEN
          IENDLOOP=63
        ELSE
          IENDLOOP=61
        ENDIF
        IJUMP=2
        IF (LTXPLC) THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=.TRUE.
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP,IJUMP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.5   STRATIFORM PRECIP

      IF (LXPLS) THEN
        ISTLOOP=62
        IF (LNEIGE) THEN
          IENDLOOP=64
        ELSE
          IENDLOOP=62
        ENDIF
        IJUMP=2
        IF (LTXPLS) THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=.TRUE.
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP,IJUMP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.6   RADIATION FLUXES

      IF(LXR) THEN
        ISTLOOP=65
        IENDLOOP=66
        IF(LTXR)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        LLALL=.TRUE.
        ILVX=NFLEVG+1
        DO JV=ISTLOOP,IENDLOOP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.7   CLOUDINESS

      IF(LXNEB) THEN
        ISTLOOP=67
        IENDLOOP=67
        IF(LTXNEB)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        ILVX=INFLEV+1
        LLALL=LTXNEB
        DO JV=ISTLOOP,IENDLOOP
          ILVBOT=INF550
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.8   TOTAL CLOUDINESS

      IF(LXNEBTT) THEN
        ISTLOOP=68
        IENDLOOP=68
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


!*    3.9   SURFACE FLUXES

      IF (LXSF) THEN
        ISTLOOP=69
        IENDLOOP=70
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


!*    3.10   SURFACE AND DEEP SOIL WATER & SNOW FLUXES

      IF (LXRES) THEN
        ISTLOOP=71
        IENDLOOP=73
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


!*    3.11   CLS "FLUXES"

      IF (LXCLS) THEN      
        ISTLOOP=74
        IENDLOOP=78
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
            IFLD(INUM)=IFIELD
            IF (JV.EQ.74.OR.JV.EQ.75) THEN
               LLVECTOR(IFIELD)=.TRUE.
            ENDIF
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
        ISTLOOP=84
        IENDLOOP=85
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF        


!*    3.12   BOTTOM LAYER FLUXES

      IF (LXBAS) THEN      
        ISTLOOP=79
        IENDLOOP=83
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
            IF (JV.EQ.80.OR.JV.EQ.81) THEN
              LLVECTOR(IFIELD)=.TRUE.
            ENDIF
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF        


!*    3.13   PARTIAL CLOUDINESS

      IF(LXNEBPA) THEN
        ISTLOOP=86
        IENDLOOP=89
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


!*    3.14   SOIL FLUXES

      IF(LXSOIL) THEN
        ISTLOOP=100
        IF (LSOLV) THEN
          IENDLOOP=108
        ELSE
          IENDLOOP=105
        ENDIF
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDXFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


      IF (IFIELD.NE.NFDXFU) THEN
        WRITE(NULOUT,*) 'THERE ARE STILL UNINITIALISED FIELDS !'
        CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
      ENDIF


!*    4.  CLOSE FILE
!         ----------

      IF (MYPROC.LE.NSTRIN) THEN
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF


!     5.    RECIEVE FIELDS
!           --------------

      DO JNUM=1,INUM
        IF (NAGDIO(1,JNUM).NE.MYPROC) THEN
          IFIELD=IFLD(JNUM)
          CALL DISGRID(JNUM,1,NGPTOT,ZFIELD(1,IFIELD))
        ENDIF
      ENDDO



!     6.    REDUCE VECTOR FIELDS
!           --------------------

      IF (LRPLANE) THEN
        Z1SGM(1:NGPTOT)=1./GM(1:NGPTOT)
        DO JF=1,NFDXFU
          IF (LLVECTOR(JF)) THEN
            DO JSTGLO=1,NGPTOT,NPROMA
              ISTGLO =JSTGLO
              IENDGLO=MIN(NGPTOT,JSTGLO+NPROMA-1)
              ZFIELD(ISTGLO:IENDGLO,JF)=ZFIELD(ISTGLO:IENDGLO,JF)
     &                                  *Z1SGM(ISTGLO:IENDGLO)
            ENDDO
          ENDIF
        ENDDO
      ENDIF


!     7.    FILL BUFFER
!           -----------

      IF (LIOXFU) THEN
        WRITE(NULOUT,*) 'I/O SCHEME ON XFU NOT IMPLEMENTED IN DM'
        CALL ABOR1('SUGRXFUDM : ABOR1 CALLED')
!       IMAXRECS=NDGEN-NDGSA+1
!       IREADS=0
!       CALL MIOBUFR(NIOXFU,NIOBFXF,ZDUM
!    &   ,ZDUM,NBLIOXF)
!       CALL MIOSREC(NIOXFU,IREADS,0,IMAXRECS,0,0)
      ENDIF

      DO JF=1,NFDXFU
        IFLDPT(JF)=JF
      ENDDO

      DO JSTGLO=1,NGPTOT,NPROMA
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IPCT=NLATPBF(1)

        DO JF=1,NFDXFU
          DO JL=1,IEND
            ZXFU(JL,IFLDPT(JF))=ZFIELD(JSTGLO+JL-1,JF)
          ENDDO
        ENDDO

        CALL SC2WRG(NPROMA,IPCT,NFDXFU,NIOXFU,NDGSA,XFUBUF,
     &   NLENXFUB,NSTAXFUB(IPCT)+(JSTGLO-IST)*NFDXFU,LIOXFU,IST,IEND,
     &   NPCKFXF,NEXPBXF,ZXFU)	
      ENDDO


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRXFUDM
