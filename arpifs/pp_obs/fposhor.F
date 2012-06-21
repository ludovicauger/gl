      SUBROUTINE FPOSHOR(KPCT,KSTGLO,
     &                   KBUFP1,KDGSA,KDGEN,PBUF1,KAFPB,KFLDFPB,
     &                   KFPB1,KDYN,KPHY,KSTALAT,CDCONF,KBUFP2,
     &                   PBUF2,KFPB2)


      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGSAL   ,NDGENG   ,
     &            NDGENL   ,NDLON    ,NDGUN    ,NDGUX    ,NDLUN    ,
     &            NDLUX    ,NFPPHYB  ,NFPDYNB
      USE YOMSC2   , ONLY : NFPWIDE
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL
      USE YOMFPSC2B, ONLY : NFPROF   ,NFPSTAP
      USE YOMFPIOS , ONLY : NIOFPR   ,NPCKFFPR ,NEXPBFPR ,NIOFPW   ,
     &            NPCKFFPW ,NEXPBFPW ,NIOFPD   ,NPCKFFPD ,NEXPBFPD ,
     &            NIOFPP   ,NPCKFFPP ,NEXPBFPP ,LIOFPR   ,LIOFPW   ,
     &            LIOFPD   ,LIOFPP
      USE YOMWFPB  , ONLY : NLENWFPBL,WFPBUF   ,NSTAWFPB
      USE YOMWFPDS , ONLY : NWFPOS   ,MBOX     ,MILA     ,MILON    ,
     &            MILOS    ,MILONN   ,MILOSS   ,MWSTD    ,MWLSM
      USE YOMRFPB  , ONLY : NLENRFPBL,RFPBUF   ,NSTARFPB
      USE YOMRFPDS , ONLY : NRFPOS   ,MFPGMO   ,MFPGNXO  ,MFPGNYO  ,
     &            MFPLSMO  ,MFPFISO  ,MFPCSTO  ,MFPCSWO  ,MFPSDO   ,
     &            MFPDSTO  ,MFPDSWO  ,MFPALBO  ,MFPEMIO  ,
     &            MFPIVEGO ,MFPRSMINO,MFPARGO  ,MFPSABO  ,MFPD2O   ,
     &            MFPDEVO  ,MFPVEGO  ,MFPGZ0O  ,MFPANIO  ,MFPDIRO  ,
     &            MFPLAIO  ,MFPZ0HO  ,MFPBSRO  ,MFPBAALO
      USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF  ,NSTADFPB
      USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF  ,NSTAPFPB
      USE YOMFPC   , ONLY : NFPCLI   ,NKORR2   ,RFPMXZ
      USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MAHS0    ,MATSI    ,
     &            MASDO    ,MADOU    ,MADOV    ,MAACT    ,MAFIS
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMCT0   , ONLY : LRPOLE   ,LMESSP   ,LALLOPR
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NFPEXT   ,NFRSTLOFF

#ifdef DOC

!**** *FPOSHOR*  - HORIZONTAL POST-PROCESSING

!     PURPOSE.
!     --------
!        PERFORM THE HORIZONTAL INTERPOLATIONS AND THE PBL DISPLACEMENT

!        Computations are DM-local if distributed memory.

!**   INTERFACE.
!     ----------
!       *CALL* *FPOSHOR*

!        EXPLICIT ARGUMENTS
!        --------------------
!     Variables KBUFP1,KBUFP2 are used only if not distributed memory.
!     Variables KFLDFPB,KFPB1,KDYN,KPHY,CDCONF,KFPB2 are DM-global.
!     Variables KPCT,KSTGLO,KDGSA,KDGEN,PBUF1,KAFPB,KSTALAT,PBUF2 are DM-local.

!     All dummy arguments are input ones.

!     KPCT   : packet pointer of the working task
!     KSTGLO : global offset (used in message passing version)
!     KBUFP1 : pointer of each packet in buffer 1
!              Used only if not distributed memory.
!     KDGSA  : first dimension of KBUFP1
!     KDGEN  : last dimension of KBUFP1
!     PBUF1  : buffer 1 which contain the fields to interpolate
!     KAFPB  : horizontal dimension of a field in the buffer
!     KFLDFPB: number of fields in buffer
!     KFPB1  : number of packets in buffer 1
!              KFPB1 is necessary equal to 1 if distributed memory.
!     KDYN   : number of dynamic fields in buffer
!     KPHY   : number of physical fields in buffer
!     KSTALAT: start adress of each latitude in rows
!     CDCONF : configuration of work
!     KBUFP2 : pointer of each packet in buffer 2
!              Used only if not distributed memory.
!     PBUF2  : buffer 2 which contain the auxillary surface fields to 
!              interpolate
!     KFPB2  : number of packets in buffer 2
!              KFPB2 is necessary equal to 1 if distributed memory.

!        IMPLICIT ARGUMENTS
!        ------------------
!          see #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        Calls SC2RDG,SC2WRG,FPSURF,FPINTDYN,FPINTPHY,FPGEO,FPVERT.
!        Is called by HPOSLAG.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 96-01-03 R. El Khatib (fullpos aladin)
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-10-13 R. El Khatib (rotation matrix includes possibly
!                                   the map factor)
!        Modified : 97-07-23 by Cristina Madeira (ISBA Fields in FULL-POS)
!        Modified : 97-10-06 by Adam Dziedzic (ISBA schema Douville Fields)
!        Modified : 98-04-10 R. El Khatib (remove NITMFPP)
!        Modified : 98-03-18 R. El Khatib (interpolated orography)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!     DUMMY (INPUT):
!     * configuration:
      CHARACTER*1,INTENT(IN) :: CDCONF
!     * scalar integers:
      INTEGER,INTENT(IN) :: KPCT,KSTGLO,KDGSA,KDGEN,KAFPB,KFLDFPB
      INTEGER,INTENT(IN) :: KFPB1,KDYN,KPHY,KFPB2
!     * control variables used only if LMESSP=.F.
      INTEGER,INTENT(IN) :: KBUFP1(KDGSA:KDGEN)
      INTEGER,INTENT(IN) :: KSTALAT(KDGSA:KDGEN)
      INTEGER,INTENT(IN) :: KBUFP2(KDGSA:KDGEN)
!     * buffers to be interpolated:
      REAL,INTENT(IN) :: PBUF1(KAFPB*KFLDFPB*KFPB1) 
      REAL,INTENT(IN) :: PBUF2(KAFPB*NFPVT0*KFPB2)

!     LOCAL:
!     * weights and indexes:
      REAL ZWFP   (NFPROMAL,NWFPOS)
      INTEGER IBOX (NFPROMAL)
      INTEGER ILA  (NFPROMAL)
      INTEGER ILON (NFPROMAL)
      INTEGER ILOS (NFPROMAL)
      INTEGER ILONN(NFPROMAL)
      INTEGER ILOSS(NFPROMAL)
!     * output climatology and geometry:
      REAL ZRFP   (NFPROMAL,NRFPOS)
      REAL ZNORDM(NFPROMAL),ZNORDL(NFPROMAL),Z1SGM2(NFPROMAL)
!     * auxillary surface fields:
      REAL, ALLOCATABLE :: ZAUX(:,:)
!     * output fields:
      REAL ZDFP(NFPROMAL,NFPDYNB), ZPFP(NFPROMAL,NFPPHYB)
!     * working arrays:
      REAL ZROT(NFPROMAL)
      INTEGER, ALLOCATABLE :: IL1(:,:)
      INTEGER, ALLOCATABLE :: IL2(:,:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1. PREPARATIONS AND ALLOCATIONS.
!           -----------------------------

      IF (CDCONF.NE.'A'.AND.NFPVT0.GT.0) THEN
        ALLOCATE(ZAUX(NFPROMAL,NFPVT0))
        IF (LALLOPR) WRITE(NULOUT,9990) 'ZAUX     ',SIZE(ZAUX),
     &   SHAPE(ZAUX)
        ALLOCATE(IL2(NFPROMAL,0:3))
 9990   FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      ENDIF

      IF (KDYN.GT.0.OR.KPHY.GT.0) THEN
        ALLOCATE(IL1(NFPROMAL,0:3))
      ENDIF

      LLPOLE=.FALSE.

      IF( LMESSP ) THEN
        IDIM1N=1-NDLON
        IDIM1X=NDLON+NDLON
        IDIM2N=NDGSAL-NFPWIDE
        IDIM2X=NDGENL+NFPWIDE
      ELSE
        IDIM1N=0
        IDIM1X=NDLON+2
        IDIM2N=NDGSAG
        IDIM2X=NDGENG 
      ENDIF

!     ------------------------------------------------------------------

!*       2. LOOP ON SUBROWS OF EACH PP. PACKET
!           ----------------------------------

      DO JBSR=1,NFPBSR(KPCT)

        IFPTR=NFPSTAP(KPCT)+JBSR
        IFPCT=IFPTR+NDGSAL-1
        IST=1
        IEND=NFPROF(IFPTR)

!        2.1 READ WEIGHTS AND INDEXES

        ISTAWFPB=NSTAWFPB(KPCT)+NFPROMAL*NWFPOS*(JBSR-1)-1
     &                         +NWFPOS*(KSTGLO-1)
        CALL SC2RDG(NFPROMAL,IFPCT,NWFPOS,NIOFPW,NDGSAL,WFPBUF,
     &              NLENWFPBL,ISTAWFPB,1,LIOFPW,IST,IEND,NPCKFFPW,
     &              NEXPBFPW,ZWFP)

        DO JFP=IST,IEND
          ILA  (JFP)=INT(ZWFP(JFP,MILA))
          IBOX (JFP)=INT(ZWFP(JFP,MBOX)) 
          ILON (JFP)=INT(ZWFP(JFP,MILON))
          ILOS (JFP)=INT(ZWFP(JFP,MILOS))
          ILONN(JFP)=INT(ZWFP(JFP,MILONN))
          ILOSS(JFP)=INT(ZWFP(JFP,MILOSS))
        ENDDO

!        2.2 READ OUTPUT GEOMETRY AND CLIMATOLOGY

        ISTARFPB=NSTARFPB(KPCT)+NFPROMAL*NRFPOS*(JBSR-1)-1
     &                         +NRFPOS*(KSTGLO-1)
        CALL SC2RDG(NFPROMAL,IFPCT,NRFPOS,NIOFPR,NDGSAL,RFPBUF,
     &              NLENRFPBL,ISTARFPB,1,LIOFPR,IST,IEND,NPCKFFPR,
     &              NEXPBFPR,ZRFP)

        DO JFP=IST,IEND
          Z1SGM2(JFP)=1./(ZRFP(JFP,MFPGMO)**2)
          ZNORDM(JFP)=ZRFP(JFP,MFPGNYO) 
          ZNORDL(JFP)=ZRFP(JFP,MFPGNXO)
        ENDDO

!        2.3 COMPUTE OUTPUT POINTS

!        2.3.1 INTERPOLATIONS FOR FIELDS OF FPBUF2.

        ZDTSGDZ=RDTDZ1/RG

        IF (CDCONF.NE.'A'.AND.NFPVT0.GT.0) THEN

          IBINL=0
          CALL FPSCAW(LRPOLE,LLPOLE,NDGLG,NFRSTLOFF,
     &     LMESSP,KAFPB,NFPROMAL,IST,IEND,KDGSA,KDGEN,
     &     IDIM1N,IDIM1X,IDIM2N,IDIM2X,
     &     NDLUN,NDLUX,NDGUN,NDGUX,
     &     NFPVT0,KSTALAT,NFPEXT,KBUFP2,IBINL,
     &     ILONN,ILON,ILOS,ILOSS,ILA,IL2)

          CALL FPSURF(NKORR2,
     &     KAFPB,IST,IEND,ZWFP(1,MWSTD),ZWFP(1,MWLSM),IL2,
     &     NFPROMAL,KFPB2,PBUF2,NFPCLI,
     &     ZRFP(1,MFPFISO),ZRFP(1,MFPLSMO),
     &     ZDTSGDZ,ZRFP(1,MFPCSTO),ZAUX)

          IF (MFPGNYO.GT.0.AND.MFPGNXO.GT.0) THEN 
            IF (MADOU.GT.0.AND.MADOV.GT.0) THEN
!                Get the direction of north pole in output system
              ZEPS=EPSILON(1.)*100.
              DO JFP=IST,IEND
                IF (ABS(ZNORDM(JFP)).LT.ZEPS) THEN
                  ZROT(JFP)=RPI*.5
                ELSE 
                  ZROT(JFP)=-ATAN(ZNORDL(JFP)/ZNORDM(JFP))
                ENDIF
              ENDDO
            ENDIF
          ENDIF

        ENDIF

        IF (MAFIS.GT.0.AND.MFPFISO.GT.0.AND.CDCONF.NE.'A') THEN
!         Test interpolated orography vs output orography : 
          ZDIFMAX=0.
          DO JFP=IST,IEND
            ZDIFMAX=MAX(ZDIFMAX,ABS(ZRFP(JFP,MFPFISO)-ZAUX(JFP,MAFIS)))
          ENDDO
          IF (ZDIFMAX.GT.RFPMXZ) THEN
            WRITE (NULOUT,FMT='(
     &       '' MAX. DIFFERENCE ENCOUNTERED '',
     &       ''BETWEEN TARGET AND INTERPOLATED OROGRAPHIES :  '',
     &       F9.2, '' J/kg '')') ZDIFMAX
            WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &       F9.2,'' J/kg '')') RFPMXZ
            WRITE (NULOUT,FMT='(
     &       '' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',
     &       ''OR INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
            CALL ABOR1 
     &       (' FPOSHOR: TARGET AND INTERPOLATED OROGRAPHIES MISMATCH ')
         ENDIF
        ENDIF

!        2.3.2 INTERPOLATIONS FOR FIELDS OF FPBUF1.

        IF (KDYN.GT.0.OR.KPHY.GT.0) THEN

          IBINL=0
          CALL FPSCAW(LRPOLE,LLPOLE,NDGLG,NFRSTLOFF,
     &     LMESSP,KAFPB,NFPROMAL,IST,IEND,KDGSA,KDGEN,
     &     IDIM1N,IDIM1X,IDIM2N,IDIM2X,
     &     NDLUN,NDLUX,NDGUN,NDGUX,
     &     KFLDFPB,KSTALAT,NFPEXT,KBUFP1,IBINL,
     &     ILONN,ILON,ILOS,ILOSS,ILA,IL1)

        ENDIF

        IF (KDYN.GT.0) THEN
          CALL FPINTDYN(NKORR2,
     &     KDYN,KAFPB,IST,IEND,ZDFP,ZWFP(1,MWSTD),PBUF1,
     &     IL1,NFPDYNB,NFPROMAL,KFLDFPB,KFPB1,IBOX)
        ENDIF

        IF (KPHY.GT.0) THEN
          CALL FPINTPHY(NKORR2,
     &     KPHY,KAFPB,IST,IEND,ZPFP,ZWFP(1,MWSTD),
     &     ZWFP(1,MWLSM),PBUF1,IL1,
     &     NFPPHYB,NFPROMAL,KFLDFPB,KFPB1,
     &     ZAUX(1,MATS0),ZAUX(1,MAHS0),ZAUX(1,MADOU),
     &     ZAUX(1,MADOV),ZAUX(1,MASDO),ZAUX(1,MAFIS),
     &     ZRFP(1,MFPFISO),ZDTSGDZ,
     &     ZRFP(1,MFPLSMO),ZRFP(1,MFPCSTO),ZRFP(1,MFPCSWO),
     &     ZRFP(1,MFPSDO), ZRFP(1,MFPDSTO),ZRFP(1,MFPDSWO),
     &     ZRFP(1,MFPALBO),ZRFP(1,MFPEMIO),ZRFP(1,MFPDEVO),
     &     ZRFP(1,MFPVEGO),ZRFP(1,MFPGZ0O),ZRFP(1,MFPANIO),
     &     ZRFP(1,MFPDIRO),ZRFP(1,MFPIVEGO),ZRFP(1,MFPRSMINO),
     &     ZRFP(1,MFPARGO),ZRFP(1,MFPSABO) ,ZRFP(1,MFPD2O),
     &     ZRFP(1,MFPLAIO),ZRFP(1,MFPZ0HO) ,ZRFP(1,MFPBSRO),
     &     ZRFP(1,MFPBAALO),
     &     ZROT,ZAUX(1,MAACT))
        ENDIF

!        2.3.3 GO TO OUTPUT GEOMETRY

        IF (MFPGMO.GT.0.OR.(MFPGNYO.GT.0.AND.MFPGNXO.GT.0)) THEN 
          CALL FPGEO(IST,IEND,NFPROMAL,ZNORDL,ZNORDM,Z1SGM2,
     &     KDYN,KPHY,ZDFP,ZPFP,NFPDYNB,NFPPHYB)
        ENDIF

!        2.3.4 PBL DISPLACEMENT

        IF (CDCONF.EQ.'Z'.OR.CDCONF.EQ.'E') THEN
          IF (NFPCLI.EQ.0) THEN
            CALL FPVERT(CDCONF,IST,IEND,KPCT,IFPCT,JBSR,KSTGLO,
     &       ZAUX(1,MATSI),ZAUX(1,MATSI),ZAUX(1,MAFIS),
     &       ZAUX(1,MAFIS),ZDFP)
          ELSE
            CALL FPVERT(CDCONF,IST,IEND,KPCT,IFPCT,JBSR,KSTGLO,
     &       ZAUX(1,MATS0),ZAUX(1,MATSI),ZAUX(1,MAFIS),
     &       ZRFP(1,MFPFISO),ZDFP)
          ENDIF
        ENDIF

!        2.5 WRITE OUT OUTPUT POINTS IN ARRAY/WORKFILE

        IF (KDYN.GT.0.AND.CDCONF.NE.'Z'.AND.CDCONF.NE.'E') THEN
          ISTADFPB=NSTADFPB(KPCT)+NFPROMAL*NFPDYNB*(JBSR-1)-1
     &     +NFPDYNB*(KSTGLO-1)
          CALL SC2WRG(NFPROMAL,IFPCT,NFPDYNB,NIOFPD,NDGSAL,
     &     GDFPBUF,NLENDFPBL,ISTADFPB,1,LIOFPD,IST,IEND,
     &     NPCKFFPD,NEXPBFPD,ZDFP)
        ENDIF
        IF (KPHY.GT.0) THEN
          ISTAPFPB=NSTAPFPB(KPCT)+NFPROMAL*NFPPHYB*(JBSR-1)-1
     &     +NFPPHYB*(KSTGLO-1)
          CALL SC2WRG(NFPROMAL,IFPCT,NFPPHYB,NIOFPP,NDGSAL,
     &     GPFPBUF,NLENPFPBL,ISTAPFPB,1,LIOFPP,IST,IEND,
     &     NPCKFFPP,NEXPBFPP,ZPFP)
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*       3. DEALLOCATIONS.
!           --------------

      IF (ALLOCATED(ZAUX)) DEALLOCATE(ZAUX)
      IF (ALLOCATED(IL1 )) DEALLOCATE(IL1)
      IF (ALLOCATED(IL2 )) DEALLOCATE(IL2)
      IF (LALLOPR) WRITE(NULOUT,9991) 'ZAUX     '
 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPOSHOR
