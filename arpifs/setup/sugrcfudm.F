      SUBROUTINE SUGRCFUDM(KFILE)

!**** *SUGRCFUDM*  - Initialize the cumulative fluxes from *FA*

!     Purpose.
!     --------
!           Initialize the cumulative fluxes fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRCFUDM(....*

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
      USE YOMCT0   , ONLY : LRPLANE  ,LIOCFU
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD
      USE YOMMP    , ONLY : MYPROC   ,NSTRIN
      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NDGSA
      USE YOMCFU   , ONLY : NFRRC    ,LSTRD    ,LSTRC    ,LTNEB    ,
     &            LSTRT    ,LFPLC    ,LFPLS    ,LFR      ,LNEB     ,
     &            LAMIP    ,LRAYS    ,LNEBTT   ,LFSF     ,LFSOIL   ,
     &            LNEBPAR  ,LTSTRD   ,LTSTRC   ,LTSTRT   ,LTFPLC   ,
     &            LTFPLS   ,LTFR     ,NFDCFU  
      USE YOMPHY   , ONLY : LNEIGE   ,LSOLV    ,LOZONE
      USE YOMDIF   , ONLY : CFIELD   ,CXREF
      USE YOMIOS   , ONLY : NIOCFU   ,NBLIOCF  ,NIOBFCF  ,NPCKFCF  ,
     &            NEXPBCF
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NLATPBF  ,NSLBR
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE YOMGC    , ONLY : GM
      USE YOMSTA   , ONLY : STPRE

      INTEGER, INTENT(IN) :: KFILE

      INTEGER IDATEF(11), IFLD(MAXFIELD), IFLDPT(NFDCFU)
      REAL ZFIELDBUF(NGPTOTG),ZFIELD(NGPTOT,NFDCFU),ZGFU(NPROMA,NFDCFU) 
      REAL Z1SGM(NGPTOT)
      LOGICAL LLALL, LLVECTOR(NFDCFU)

      INTERFACE
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*    1.    PREPARATIONS.
!           -------------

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
        IF (KFILE.EQ.6) THEN
          IFILE=30
        ELSE
          IFILE=KFILE
        ENDIF
        CALL OPENFA(IFILE,IUNTIN,IDEB,IFIN,INDEX,IDATEF)
      ENDIF

!     3.    READ & SEND FIELDS.
!           -------------------

!*    3.1   GRAVITY WAVE DRAG MOMENTUM FLUX

      IF(LSTRD) THEN
        ISTLOOP=1
        IENDLOOP=2
        IF(LTSTRD)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=LTSTRD
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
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
              CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.2   CONVECTIVE Q & CPT MOMENTUM FLUXES

      IF(LSTRC) THEN
        ISTLOOP=3
        IENDLOOP=6
        IF(LTSTRC)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=LTSTRC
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
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
              IF (JV.EQ.3.OR.JV.EQ.4) THEN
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
              CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.3   TURBULENT Q & CPT  MOMENTUM FLUXES

      IF(LFSF.OR.LSTRT) THEN
        ISTLOOP=7
        IF (LSTRT) THEN
          IENDLOOP=10
        ELSE
          IENDLOOP=8
        ENDIF
        IF(LTSTRT)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=LTSTRT
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
              IF (JV.EQ.7.OR.JV.EQ.8) THEN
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
              CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.4   CONVECTIVE PRECIPITATIONS

      IF (LFPLC) THEN
        ISTLOOP=11
        IF (LNEIGE) THEN
          IENDLOOP=13
        ELSE
          IENDLOOP=11
        ENDIF
        IJUMP=2
        IF (LTFPLC) THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=LTFPLC
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP,IJUMP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.5   STRATIFORM PRECIP

      IF (LFPLS) THEN
        ISTLOOP=12
        IF (LNEIGE) THEN
          IENDLOOP=14
        ELSE
          IENDLOOP=12
        ENDIF
        IJUMP=2
        IF (LTFPLS) THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=0
        ENDIF
        LLALL=LTFPLS
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP,IJUMP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.6   RADIATION FLUXES

      IF(LFR) THEN
        ISTLOOP=15
        IENDLOOP=16
        IF(LTFR)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        LLALL=LTFR
        ILVX=INFLEV+1
        DO JV=ISTLOOP,IENDLOOP
          ILVBOT=-9
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.7   CLOUDINESS

      IF(LNEB) THEN
        ISTLOOP=17
        IENDLOOP=17
        IF(LTNEB)THEN
          INFLEV=NFLEVG
        ELSE
          INFLEV=1
        ENDIF
        ILVX=INFLEV+1
        LLALL=LTNEB
        DO JV=ISTLOOP,IENDLOOP
          ILVBOT=INF550
          DO JLEV=0,INFLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.8   TOTAL CLOUDINESS

      IF(LNEBTT) THEN
        ISTLOOP=18
        IENDLOOP=18
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


!*    3.9   SURFACE FLUXES

      IF (LFSF) THEN
        ISTLOOP=34
        IENDLOOP=37
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


!*    3.10   SOIL FLUXES

      IF (LFSOIL) THEN
        ISTLOOP=90
        IF (LSOLV) THEN
          IENDLOOP=97
        ELSE
          IENDLOOP=94
        ENDIF
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


!*    3.11   "AMIP" FLUXES (INCLUDING OZONE)

      IF (LFSF.OR.LAMIP) THEN      ! LAMIP or LFSF
        ISTLOOP=25
        IENDLOOP=25
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
        IF (LAMIP) THEN      !  LAMIP only
          ISTLOOP=19
          IF (LOZONE) THEN
            IENDLOOP=24
          ELSE
            IENDLOOP=21
          ENDIF
          DO JV=ISTLOOP,IENDLOOP
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
          IF (LOZONE) THEN      ! more O3 in LAMIP
            ISTLOOP=26
            IENDLOOP=27
            DO JV=ISTLOOP,IENDLOOP
              IFIELD=IFIELD+1
              INUM=INUM+1
              IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
                IFLD(INUM)=IFIELD
                IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                  CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &             INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
                  CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                  ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
                ENDIF
              ELSE
                WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
                CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
              ENDIF
            ENDDO
            ISTLOOP=38
            IENDLOOP=39
            DO JV=ISTLOOP,IENDLOOP
              IFIELD=IFIELD+1
              INUM=INUM+1
              IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
                IFLD(INUM)=IFIELD
                IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                  CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &             INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
                  CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                  ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
                ENDIF
              ELSE
                WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
                CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
              ENDIF
            ENDDO
          ENDIF    ! more O3 in LAMIP
        ENDIF	   ! LAMIP only
      ENDIF        ! LAMIP or LFSF


!*    3.12   CLEAR SKY RADIATION RELATED FLUXES

      IF(NFRRC.NE.0) THEN
        ISTLOOP=28
        IENDLOOP=29
        INFLEV=NFLEVG
        LLALL=.TRUE.
        ILVX=INFLEV+1
        IJMPLEV=NFLEVG
        DO JV=ISTLOOP,IENDLOOP
          ILVBOT=-9
          DO JLEV=0,INFLEV,IJMPLEV
            IFIELD=IFIELD+1
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &           INDEX,ZFIELDBUF,JLEV,ILVX,ILVBOT,.FALSE.,LLALL)
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE
              WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
              CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
            ENDIF
          ENDDO
        ENDDO
      ENDIF


!*    3.14   MORE RADIATIVE FLUXES

      IF(LRAYS) THEN
        ISTLOOP=30
        IENDLOOP=33
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


!*    3.14   PARTIAL CLOUDINESS

      IF(LNEBPAR) THEN
        ISTLOOP=40
        IENDLOOP=43
        DO JV=ISTLOOP,IENDLOOP
          IFIELD=IFIELD+1
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD.AND.IFIELD.LE.NFDCFU) THEN
            IFLD(INUM)=IFIELD
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              CALL RDFUFA(IUNTIN,CXREF(JV),CFIELD(JV),IDEB,IFIN,
     &         INDEX,ZFIELDBUF,0,1,-9,.FALSE.,.TRUE.)
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
              ZFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
            CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
          ENDIF
        ENDDO
      ENDIF


      IF (IFIELD.NE.NFDCFU) THEN
        WRITE(NULOUT,*) 'THERE ARE STILL UNINITIALISED FIELDS !'
        CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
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
        DO JF=1,NFDCFU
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

      IF (LIOCFU) THEN
        WRITE(NULOUT,*) 'I/O SCHEME ON CFU NOT IMPLEMENTED IN DM'
        CALL ABOR1('SUGRCFUDM : ABOR1 CALLED')
!       IMAXRECS=NDGEN-NDGSA+1
!       IREADS=0
!       CALL MIOBUFR(NIOCFU,NIOBFCF,ZDUM
!    &   ,ZDUM,NBLIOCF)
!       CALL MIOSREC(NIOCFU,IREADS,0,IMAXRECS,0,0)
      ENDIF

      DO JF=1,NFDCFU
        IFLDPT(JF)=JF
      ENDDO

      DO JSTGLO=1,NGPTOT,NPROMA

        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IPCT=NLATPBF(1)

        DO JF=1,NFDCFU
          DO JL=1,IEND
            ZGFU(JL,IFLDPT(JF))=ZFIELD(JSTGLO+JL-1,JF)
          ENDDO
        ENDDO

        CALL SC2WRG(NPROMA,IPCT,NFDCFU,NIOCFU,NDGSA,GFUBUF,
     &   NLENGFUB,NSTAGFUB(IPCT)+(JSTGLO-IST)*NFDCFU,LIOCFU,IST,IEND,
     &   NPCKFCF,NEXPBCF,ZGFU)	

      ENDDO


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGRCFUDM
