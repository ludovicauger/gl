      SUBROUTINE FPINTPHY(KORR2,KPHY,KAFPB,KST,KEND,PRPHY,PWSTD,PWLSM,
     &                 PBUF,KL0,KFPPHYB,
     &                 KFPROMA,KFLDFPB,KFPB1,PFTS,PFHS,PFDOU,PFDOV,
     &                 PFDOG,PFISI,PFISO,PDTSGDZ,PLSMO,
     &                 PCSTO,PCSWO,PSDO,PDSTO,PDSWO,
     &                 PALBO,PEMIO,PDEVO,PVEGO,PGZ0O,PANIO,PDIRO,
     &                 PIVEGO,PRSMINO,PARGO,PSABO,PD2O,PLAIO,PZ0HO,
     &                 PBSRO,PBAALO,
     &                 PROT,PFACT)


      USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS  ,CNLSM    ,
     &            CNGFIS   ,CNST     ,CNDST    ,CNRDST   ,CNSSW    ,
     &            CNDSW    ,CNSD     ,CNSR     ,CNAL     ,CNEMIS   ,
     &            CNSDOG   ,CNVEG    ,CNACOT   ,CNDPAT   ,CNSTL1   ,
     &            CNSTL2   ,CNSTL3   ,CNSTL4   ,CNSWL1   ,CNSWL2   ,
     &            CNSWL3   ,CNSWL4   ,CNSRC    ,CNASQ    ,CNSKT    ,
     &            CNCLSP   ,CNCCP    ,CNCLSS   ,CNCCSF   ,CNCSSR   ,
     &            CNCTSR   ,CNXTCC   ,CNX2T    ,CNX2RH   ,CNXCCC   ,
     &            CNXHCC   ,CNXMCC   ,CNXLCC   ,CNXX2T   ,CNXN2T   ,
     &            CNXLSP   ,CNXCP    ,CNXLSS   ,CNXCSF   ,CNXSSR   ,
     &            CNXTSR   ,CNBSR    ,CNIVEG   ,CNRSMIN  ,CNARG    ,
     &            CNSAB    ,CND2     ,CNLAI    ,CNHV     ,CNZ0H    ,
     &            CNIC     ,CNBAAL   ,CNALSN   ,CNSNDE   ,CNFDSW   , 
     &            CNX10U   ,CNX10V   ,CNX2SH   ,CNCUSS   ,CNCVSS   ,
     &            CNCUGW   ,CNCVGW   ,CNCHAR
      USE YOMFPC   , ONLY : NFPCLI   ,WSXO     ,WDXO
      USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE PTRFP4   , ONLY : NFLDFPP
      USE YOMCST   , ONLY : RPI      ,RG       ,RTT
      USE YOMPHY1  , ONLY : ALBMAX   ,ALBMIN   ,RHOMAX   ,RHOMIN   ,
     &            GWPIMX
      USE YOMFPG   , ONLY : LFPOSHOR

#ifdef DOC

!**** *FPINTPHY*  - FULL-POS interpolator

!     PURPOSE.
!     --------
!        Performs 12-points interpolations for each point of each field
!        within a post-processing subrow.
!        Land-sea mask is taken into account for the surface variables.
!        There is a special treatment for precipitation fluxes, min. and
!        max. temperature.
!        Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16

!        Calculations are DM-local if distributed memory.

!**   INTERFACE.
!     ----------
!       *CALL* *FPINTPHY*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KORR2,KPHY,KFPPHYB,KFLDFPB,KFPB1,PDTSGDZ are DM-global.
!        Variables KAFPB,KST,KEND,PRPHY,PWSTD,PWLSM,PBUF,KL0,
!                  KFPROMA,PFTS,PFHS,PFDOU,PFDOV,PFDOG,PFISI,PFISO,PLSMO,
!                  PCSTO,PCSWO,PSDO,PDSTO,PDSWO,PALBO,PEMIO,PDEVO,PVEGO,
!                  PGZ0O,PANIO,PDIRO,PROT,PFACT are DM-local.

!        INPUT:
!         KORR2  : second control integer for kind of
!                  correction to perform after interpolations.
!         KPHY   : number of physical fields in buffer
!         KAFPB  : horizontal dimension of a field in the buffer
!         KST    : first output point in row
!         KEND   : last output point in row
!         PWSTD  : weights for interpolations
!         PWLSM  : weights for interpolations with land-sea mask
!         PBUF   : buffer which contain the fields to interpolate
!         KL0    : index of the four western point (numbered 13, 7, 9, 15)
!                  of the 16 points interpolation grid.
!         KFPPHYB: max. number of fields for physics
!         KFPROMA: length of the output subrow
!         KFLDFPB: number of fields in buffer
!         KFPB1  : number of packets in buffer
!                  KFPB1 is necessary equal to 1 if distributed memory.
!         PFTS   : corrected output surface temperature
!         PFHS   : corrected output surface moisture
!         PFDOU  : orography orientation 
!                  (unreduced zonal momentum in output system)
!         PFDOV  : orography orientation 
!                  (unreduced meridian momentum in output system)
!         PFDOG  : standard deviation of orography (interpolated) **2 
!         PFISO  : output surface geopotential
!         PFISI  : interpolated input surface geopotential
!         PDTSGDZ: (1./g)*(dT/dz)
!         PLSMO  : output land-sea mask
!         PCSTO  : output climatological surface temperature
!         PCSWO  : output climatological relative surface moisture
!         PSDO   : output climatological snow cover
!         PDSTO  : output climatological deep soil temperature
!         PDSWO  : output climatological relative deep soil moisture
!         PALBO  : output Albedo
!         PEMIO  : output Emissivity
!         PDEVO  : output Standard deviation * g 
!         PVEGO  : output Vegetation
!         PGZ0O  : output Z0*g
!         PANIO  : output Anisotropy
!         PDIRO  : output Direction
!         PIVEGO : output climatological type of vegetation
!         PRSMINO: output climatological stomatal minimum resistance
!         PARGO  : output climatological percentage of clay within soil
!         PSABO  : output climatological percentage of sand within soil
!         PD2O   : output climatological root depth
!         PLAIO  : output climatological leaf area index
!         PZ0HO  : output climatological roughness length for heat * g
!         PBSRO  : output climatological Z0 orography (times g)
!         PBAALO : output climatological bareground albedo
!         PROT   : direction of north pole in output system
!         PFACT  : Module of orography orientation

!        OUTPUT:
!         PRPHY  : output row for physics

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       Calls FPINT12 and FPMIMAX.
!       Is called by FPOSHOR.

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
!        Modified by K. YESSAD (MARCH 1997):
!         - rewriting in a way more consistent with semi-Lagrangian code,
!           using array KL0, prior to parallelisation.
!         - parallelisation of FULL-POS.
!         - some cleaning.
!        Modified : 97-07-23 by Cristina Madeira (ISBA Fields in FULL-POS)
!        Modified : 97-10-06 by Adam Dziedzic (ISBA schema Douville Fields
!                                              in FULL-POS)
!        Modified : 97-12-16 by Dominique Giard (frozen deep soil water)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      INTEGER,INTENT(IN) :: KORR2,KPHY,KAFPB,KST,KEND
      REAL,INTENT(IN) :: PDTSGDZ
      INTEGER,INTENT(IN) :: KFPPHYB,KFPROMA,KFLDFPB,KFPB1
      REAL,INTENT(IN) :: PWSTD(KFPROMA,12), PWLSM(KFPROMA,12)
      REAL,INTENT(IN) :: PBUF(KAFPB*KFLDFPB*KFPB1)
      INTEGER,INTENT(IN) :: KL0(KFPROMA,0:3)
      REAL,INTENT(IN) :: PFTS(KFPROMA), PFHS(KFPROMA), PROT(KFPROMA)
      REAL,INTENT(IN) :: PFDOU(KFPROMA), PFDOV(KFPROMA),PFDOG(KFPROMA)
      REAL,INTENT(IN) :: PFACT(KFPROMA)
      REAL,INTENT(IN) :: PLSMO(KFPROMA), PFISI(KFPROMA), PFISO(KFPROMA)
      REAL,INTENT(IN) :: PCSTO(KFPROMA), PCSWO(KFPROMA), PSDO (KFPROMA)
      REAL,INTENT(IN) :: PDSTO(KFPROMA), PDSWO(KFPROMA), PDIRO(KFPROMA)
      REAL,INTENT(IN) :: PIVEGO(KFPROMA),PRSMINO(KFPROMA),PARGO(KFPROMA)
      REAL,INTENT(IN) :: PSABO (KFPROMA),PD2O   (KFPROMA),PLAIO(KFPROMA)
      REAL,INTENT(IN) :: PZ0HO (KFPROMA) 
      REAL,INTENT(IN) :: PALBO(KFPROMA), PEMIO(KFPROMA), PDEVO(KFPROMA)
      REAL,INTENT(IN) :: PVEGO(KFPROMA), PGZ0O(KFPROMA), PANIO(KFPROMA)
      REAL,INTENT(IN) :: PBSRO (KFPROMA), PBAALO (KFPROMA)
!     OUTPUT:
      REAL,INTENT(OUT) :: PRPHY(KFPROMA,KFPPHYB)
!     LOCAL:
      CHARACTER*16 CLP
      CHARACTER*7 CLLOCK
      REAL ZNULL(KFPROMA), ZDT  (KFPROMA)
      REAL ZSCAL(KFPROMA), ZWSCAL(KFPROMA)
      REAL ZMIN (KFPROMA), ZMAX  (KFPROMA)
      REAL ZX   (KFPROMA), Z2ALPHA(KFPROMA)
      REAL ZC1(KFPROMA),ZC2(KFPROMA),ZC3(KFPROMA),ZCG(KFPROMA),
     &     ZCN(KFPROMA),ZCT(KFPROMA),ZNEIJG(KFPROMA),ZNEIJV(KFPROMA),
     &     ZWFC(KFPROMA),ZWPMX(KFPROMA),ZWSEQ(KFPROMA),
     &     ZWSMX(KFPROMA),ZWWILT(KFPROMA),ZSNDE(KFPROMA)

!     ------------------------------------------------------------------

!*       1. PHYSICS
!           -------

      ZNULL(KST:KEND)=0.
      ZSCAL(KST:KEND)=1.

      DO JFLD=1,KPHY

        IADD=KAFPB*(JFLD-1)

        IF (NPHYFPB.GT.0.AND.JFLD.LE.NPHYFPB) THEN

          CLP=CNAMPDS(NFLDFPP(JFLD))
          IF (CLP.EQ.CNST) THEN
            IF (NFPCLI.EQ.0) THEN
!                Interpolate Ts
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ELSEIF (NFPCLI.EQ.1) THEN
!             Interpolate Ts ( don't do altitude correction if KORR2=1) 
                IF( KORR2.EQ.1 ) THEN 
                CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &           PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &           KFPB1,.FALSE.,0,KORR2,ZDT,ZNULL,ZNULL,
     &           ZDUM,ZDUM,ZDUM,ZDUM)
              ELSE
                DO JI=KST,KEND
                  ZDT(JI)=PDTSGDZ*(PFISO(JI)-PFISI(JI))
                ENDDO
                CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &           PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &           KFPB1,.TRUE.,0,KORR2,ZDT,ZNULL,ZNULL,
     &           ZDUM,ZDUM,ZDUM,ZDUM)              
              ENDIF
            ELSEIF (NFPCLI.GE.2) THEN
!                Interpolate anomaly of Ts-T*
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.TRUE.,0,KORR2,PCSTO,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSKT) THEN
!             ECMWF extra fields
            IF (NFPCLI.LE.1) THEN
!                Interpolate skin temperature
!                DO JI=KST,KEND
!                  ZDT(JI)=PDTSGDZ*(PFISO(JI)-PFISI(JI))
!                ENDDO
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZDT,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ENDIF               
          ELSEIF (CLP.EQ.CNDST) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate anomaly of Tp-Ts
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.TRUE.,1,KORR2,PFTS,PFTS,PLSMO,
     &         ZDUM,ZDUM,ZSCAL,ZDUM)
            ELSEIF (NFPCLI.GE.2) THEN
!                Interpolate anomaly of Tp-T*
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.TRUE.,1,KORR2,PDSTO,PFTS,PLSMO,
     &         ZDUM,ZDUM,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSTL1) THEN
!             ECMWF extra fields
            IF (NFPCLI.LE.1) THEN
!                Interpolate STL1
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,PFTS,PFTS,PLSMO,
     &         ZDUM,ZDUM,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSTL2) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate STL2
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,PFTS,PFTS,PLSMO,
     &         ZDUM,ZDUM,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSTL3) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate STL3
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,PFTS,PFTS,PLSMO,
     &         ZDUM,ZDUM,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSTL4) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate STL4
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,PFTS,PFTS,PLSMO,
     &         ZDUM,ZDUM,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSSW) THEN
            ZMIN(KST:KEND)=0.
            ZMAX(KST:KEND)=1.
            IF (NFPCLI.LE.1) THEN
!             Interpolate Ws/Wsmax
              ZWSCAL(KST:KEND)=WSXO
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,3,KORR2,ZNULL,
     &         ZNULL,PLSMO,ZMIN,ZMAX,ZWSCAL,ZDUM)
            ELSEIF(NFPCLI.LE.2)THEN
!             Interpolate anomaly of Ws/Wsmax
              ZWSCAL(KST:KEND)=WSXO
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.TRUE.,3,KORR2,PCSWO,
     &         ZNULL,PLSMO,ZMIN,ZMAX,ZWSCAL,ZDUM)
            ELSE
!             Interpolate anomaly of Ws/Wsmax, Wsmax computed by ACSOL (ISBA scheme)
              LLHMT=.FALSE.
              CLLOCK='ACSOL  '
              ZSNDE(KST:KEND)=RHOMAX
              CALL ACSOL(KST,KEND,KFPROMA,PARGO,PD2O,PGZ0O,PBSRO,PLSMO,
     &         PIVEGO,ZSNDE,PSABO,PSDO,PFTS,PVEGO,PDSWO,ZNULL,PCSWO,
     &         LLHMT,ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,ZWFC,ZWPMX,
     &         ZWSEQ,ZWSMX,ZWWILT,CLLOCK)
              ZWSCAL(KST:KEND)=ZWSMX(KST:KEND)
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.TRUE.,3,KORR2,PCSWO,
     &         ZNULL,PLSMO,ZMIN,ZMAX,ZWSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSRC) THEN
!             ECMWF extra fields
            IF (NFPCLI.LE.1) THEN
!                Interpolate soil reservoir contents 
              ZMIN(KST:KEND)=0.
              ZMAX(KST:KEND)=1.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,1,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNCHAR) THEN
!             ECMWF extra fields
            IF (NFPCLI.LE.1) THEN
	      ZMIN(KST:KEND)=0.005
              ZWSCAL(KST:KEND)=0.018
!                Interpolate Charnock parameter
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,3,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZDUM,ZWSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNDSW) THEN
            ZMIN(KST:KEND)=0.
            ZMAX(KST:KEND)=1.
            IF (NFPCLI.LE.1) THEN
!             Interpolate Wd/Wdmax
              ZWSCAL(KST:KEND)=WDXO
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,3,KORR2,
     &         ZNULL,ZNULL,PLSMO,ZMIN,ZMAX,ZWSCAL,ZDUM)
            ELSEIF(NFPCLI.LE.2)THEN
!             Interpolate anomaly of Wd/Wdmax
              ZWSCAL(KST:KEND)=WDXO
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.TRUE.,3,KORR2,PDSWO,
     &         ZNULL,PLSMO,ZMIN,ZMAX,ZWSCAL,ZDUM)
            ELSE
!             Interpolate anomaly of Wd/Wdmax, Wdmax computed by ACSOL (ISBA scheme)
              LLHMT=.FALSE.
              CLLOCK='ACSOL  '
              ZSNDE(KST:KEND)=RHOMAX
              CALL ACSOL(KST,KEND,KFPROMA,PARGO,PD2O,PGZ0O,PBSRO,
     &         PLSMO,PIVEGO,ZSNDE,PSABO,PSDO,PFTS,PVEGO,PDSWO,ZNULL,
     &         PCSWO,LLHMT,ZC1,ZC2,ZC3,ZCG,ZCN,ZCT,ZNEIJG,ZNEIJV,ZWFC,
     &         ZWPMX,ZWSEQ,ZWSMX,ZWWILT,CLLOCK)
              ZWSCAL(KST:KEND)=ZWPMX(KST:KEND)
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.TRUE.,3,KORR2,PDSWO,
     &         ZNULL,PLSMO,ZMIN,ZMAX,ZWSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNFDSW) THEN
!           Interpolate Wfd
            ZMIN(KST:KEND)=0.
            ZMAX(KST:KEND)=GWPIMX
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &       KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,6,KORR2,ZNULL,
     &       ZNULL,PLSMO,ZMIN,ZMAX,ZSCAL,ZDUM)
          ELSEIF (CLP.EQ.CNSWL1) THEN
!             ECMWF extra fields
            IF (NFPCLI.LE.1) THEN
!                Interpolate SWL1
              ZD=0.07
              ZMIN(KST:KEND)=0.
              ZMAX(KST:KEND)=0.472*ZD*1000.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,2,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSWL2) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate SWL2
              ZD=0.21
              ZMIN(KST:KEND)=0.
              ZMAX(KST:KEND)=0.472*ZD*1000.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,2,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSWL3) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate SWL3
              ZD=0.72
              ZMIN(KST:KEND)=0.
              ZMAX(KST:KEND)=0.472*ZD*1000.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,2,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSWL4) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate SWL4
              ZD=1.89
              ZMIN(KST:KEND)=0.
              ZMAX(KST:KEND)=0.472*ZD*1000.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,2,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNASQ) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate apparent surface humidity
              ZMIN(KST:KEND)=0.
              ZMAX(KST:KEND)=1.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,ZSCAL,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSD) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate snow cover
              IF (KORR2.EQ.1) THEN
                ICORR=1
              ELSEIF (KORR2.EQ.2) THEN
                ICORR=2
              ENDIF
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,ICORR,KORR2,ZNULL,PFTS,
     &         PLSMO,ZDUMM,ZDUM,ZSCAL,RTT)
            ELSE
!                Interpolate snow cover anomaly
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.TRUE.,2,KORR2,PSDO,PFTS,PLSMO,
     &         ZDUMM,ZDUM,ZSCAL,RTT)
            ENDIF
          ELSEIF (CLP.EQ.CNRDST) THEN
!             Interpolated surface temperature
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZDUM,ZDUM,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNAL) THEN
            IF (NFPCLI.GE.2) THEN
!                Copy Albedo from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PALBO(JI)
              ENDDO
            ELSE
!                interpolate
              ZMIN(KST:KEND)=0.07
              ZMAX(KST:KEND)=0.8
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZMIN,ZMAX,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNEMIS) THEN
            IF (NFPCLI.GE.2) THEN
!                Copy Emissivity from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PEMIO(JI)
              ENDDO
            ELSE
!                interpolate
              ZMIN(KST:KEND)=0.
              ZMAX(KST:KEND)=1.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZMIN,ZMAX,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSDOG) THEN
            IF (NFPCLI.GE.2) THEN
!                Copy standard deviation of orography from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PDEVO(JI)
              ENDDO
            ELSE
!                interpolate
              ZMIN(KST:KEND)=0.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,4,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZMIN,ZMAX,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNVEG) THEN
            IF (NFPCLI.GE.2) THEN
!                Copy Vegetation from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PVEGO(JI)
              ENDDO
            ELSE
!                interpolate
              ZMIN(KST:KEND)=0.
              ZMAX(KST:KEND)=1.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZMIN,ZMAX,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSR) THEN
            IF (NFPCLI.GE.2) THEN
!                Copy roughness lenth*g from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PGZ0O(JI)
              ENDDO
            ELSE
!                interpolate
              ZMIN(KST:KEND)=0.001*RG
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,4,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZMIN,ZMAX,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNACOT) THEN
            IF (NFPCLI.GE.2) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PANIO(JI)
              ENDDO
            ELSEIF (.NOT.LFPOSHOR) THEN
!                No "interpolation" ==> no convolution/deconvolution
              ZMIN(KST:KEND)=0.
              ZMAX(KST:KEND)=1.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZMIN,ZMAX,ZDUM,ZDUM)
            ELSE
!                Deconvolution of vector (sigma**2)*(1-gamma)/(1+gamma)
!                When the tensor is isotropic, the anisotropy is 1.
              ZEPS=EPSILON(1.)*10000.
              DO JI=KST,KEND
                IF (PFACT(JI).LT.ZEPS) THEN
                  PRPHY(JI,JFLD)=1. 
                ELSE
                  PRPHY(JI,JFLD)=MAX(0.,(PFDOG(JI)-PFACT(JI))
     &             /MAX(ZEPS,PFDOG(JI)+PFACT(JI)))
                ENDIF
              ENDDO
            ENDIF
          ELSEIF (CLP.EQ.CNDPAT) THEN
            IF (NFPCLI.GE.2) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PDIRO(JI)
              ENDDO
            ELSEIF (.NOT.LFPOSHOR) THEN
!                No "interpolation" ==> no convolution/deconvolution
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
!                Deconvolution of vector (sigma**2)*(1-gamma)/(1+gamma)
!                When the tensor is isotropic, the direction is 0.
              ZEPS=EPSILON(1.)*10000.
              DO JI=KST,KEND
                IF (PFACT(JI).LT.ZEPS) THEN
                  Z2ALPHA(JI)=0.
                ELSE 
                  IF (ABS(PFDOU(JI)).LE.ZEPS) THEN
                    Z2ALPHA(JI)=RPI*.5
                  ELSE
                    Z2ALPHA(JI)=ATAN(PFDOV(JI)/PFDOU(JI))
                  ENDIF
                ENDIF
              ENDDO
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=0.5*Z2ALPHA(JI)+PROT(JI)
              ENDDO
            ENDIF
!             Set direction between -pi/2 and pi/2
            DO JI=KST,KEND
              PRPHY(JI,JFLD)=ATAN(TAN(PRPHY(JI,JFLD)))
            ENDDO
          ELSEIF (CLP.EQ.CNIVEG) THEN
            IF (NFPCLI.GE.3) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PIVEGO(JI)
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              CALL ABOR1
     &         ('FPINTPHY : FOR ISBA FIELDS NFPCLI SHOULD BE 3')
            ELSEIF(.NOT.LFPOSHOR) THEN
!             No "interpolation" 
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
!             Security :
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=NINT(PRPHY(JI,JFLD))
              ENDDO
            ELSE
              CALL ABOR1
     &         ('FPINTPHY : INTERPOLATION NOT ALLOWED ON ISBA FIELDS')
            ENDIF
          ELSEIF (CLP.EQ.CNRSMIN) THEN
            IF (NFPCLI.GE.3) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PRSMINO(JI)
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              CALL ABOR1
     &         ('FPINTPHY : FOR ISBA FIELDS NFPCLI SHOULD BE 3')
            ELSEIF(.NOT.LFPOSHOR) THEN
!             No "interpolation" 
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL ABOR1
     &         ('FPINTPHY : INTERPOLATION NOT ALLOWED ON ISBA FIELDS')
            ENDIF
          ELSEIF (CLP.EQ.CNARG) THEN
            IF (NFPCLI.GE.3) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PARGO(JI)
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              CALL ABOR1
     &         ('FPINTPHY : FOR ISBA FIELDS NFPCLI SHOULD BE 3')
            ELSEIF(.NOT.LFPOSHOR) THEN
!             No "interpolation" 
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL ABOR1
     &         ('FPINTPHY : INTERPOLATION NOT ALLOWED ON ISBA FIELDS')
            ENDIF
          ELSEIF (CLP.EQ.CNSAB) THEN
            IF (NFPCLI.GE.3) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PSABO(JI)
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              CALL ABOR1
     &         ('FPINTPHY : FOR ISBA FIELDS NFPCLI SHOULD BE 3')
            ELSEIF(.NOT.LFPOSHOR) THEN
!             No "interpolation"
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL ABOR1
     &         ('FPINTPHY : INTERPOLATION NOT ALLOWED ON ISBA FIELDS')
            ENDIF
          ELSEIF (CLP.EQ.CND2) THEN
            IF (NFPCLI.GE.3) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PD2O(JI)
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              CALL ABOR1
     &         ('FPINTPHY : FOR ISBA FIELDS NFPCLI SHOULD BE 3')
            ELSEIF(.NOT.LFPOSHOR)  THEN
!             No "interpolation"
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL ABOR1
     &         ('FPINTPHY : INTERPOLATION NOT ALLOWED ON ISBA FIELDS')
            ENDIF
          ELSEIF (CLP.EQ.CNLAI) THEN
            IF (NFPCLI.GE.3) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PLAIO(JI)
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              CALL ABOR1
     &         ('FPINTPHY : FOR ISBA FIELDS NFPCLI SHOULD BE 3')
            ELSEIF(.NOT.LFPOSHOR)  THEN
!             No "interpolation" 
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL ABOR1
     &         ('FPINTPHY : INTERPOLATION NOT ALLOWED ON ISBA FIELDS')
            ENDIF
          ELSEIF (CLP.EQ.CNHV) THEN
            IF (LFPOSHOR) THEN
!             Actual interpolation without object
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=1.
              ENDDO
            ELSE
!             Buffer transfer
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNZ0H) THEN
            IF (NFPCLI.GE.3) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PZ0HO(JI)
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              CALL ABOR1
     &         ('FPINTPHY : FOR ISBA FIELDS NFPCLI SHOULD BE 3')
            ELSEIF(.NOT.LFPOSHOR)  THEN
!             No "interpolation" 
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL ABOR1
     &         ('FPINTPHY : INTERPOLATION NOT ALLOWED ON ISBA FIELDS')
            ENDIF
          ELSEIF (CLP.EQ.CNIC) THEN
            IF (LFPOSHOR) THEN
!             Actual interpolation without object
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=0.
              ENDDO
            ELSE
!             Buffer transfer
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNBSR) THEN
            IF (NFPCLI.GE.3) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PBSRO(JI)
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              CALL ABOR1
     &         ('FPINTPHY : FOR ISBA FIELDS NFPCLI SHOULD BE 3')
            ELSEIF(.NOT.LFPOSHOR) THEN
!             No "interpolation" 
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL ABOR1
     &         ('FPINTPHY : INTERPOLATION NOT ALLOWED ON ISBA FIELDS')
            ENDIF
          ELSEIF (CLP.EQ.CNBAAL) THEN
            IF (NFPCLI.GE.3) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PBAALO(JI)
              ENDDO
            ELSEIF (NFPCLI.EQ.2) THEN
              CALL ABOR1
     &         ('FPINTPHY : FOR ISBA FIELDS NFPCLI SHOULD BE 3')
            ELSEIF(.NOT.LFPOSHOR) THEN
!             No "interpolation"
              ZMIN(KST:KEND)=0.05
              ZMAX(KST:KEND)=0.80 
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,0,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZMIN,ZMAX,ZDUM,ZDUM)
            ELSE
              CALL ABOR1
     &         ('FPINTPHY : INTERPOLATION NOT ALLOWED ON ISBA FIELDS')
            ENDIF
          ELSEIF (CLP.EQ.CNALSN) THEN
            ZMIN(KST:KEND)=ALBMIN
            ZMAX(KST:KEND)=ALBMAX
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &       KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,6,KORR2,
     &       ZNULL,ZNULL,ZNULL,ZMIN,ZMAX,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNSNDE) THEN
            ZMIN(KST:KEND)=RHOMIN
            ZMAX(KST:KEND)=RHOMAX
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &       KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,6,KORR2,
     &       ZNULL,ZNULL,ZNULL,ZMIN,ZMAX,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNLSM) THEN
            IF (NFPCLI.GE.1) THEN
!             Copy Land-sea mask from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PLSMO(JI)
              ENDDO
            ELSE
!             interpolate
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWSTD,PBUF,
     &         KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1,.FALSE.,5,KORR2,
     &         ZNULL,ZNULL,ZNULL,ZDUM,ZDUM,ZDUM,ZDUM)
            ENDIF              
          ELSEIF (CLP.EQ.CNGFIS) THEN
            IF (NFPCLI.GE.1) THEN
!                Copy surf.geopotential from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PFISO(JI)
              ENDDO
            ELSE
!                interpolate
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ENDIF              
          ELSE
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZDUM,ZDUM,ZDUM,ZDUM)
          ENDIF

        ELSEIF (NCFUFPB.GT.0.AND.
     &        JFLD.GT.NPHYFPB.AND.JFLD.LE.NPHYFPB+NCFUFPB) THEN

          CLP=CNAMCDS(NFLDFPP(JFLD))
          IF (CLP.EQ.CNCLSP.OR.CLP.EQ.CNCCP.OR.
     &     CLP.EQ.CNCLSS.OR.CLP.EQ.CNCCSF) THEN
            ZMIN(KST:KEND)=0.
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,7,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZMIN,ZDUM,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNCSSR.OR.CLP.EQ.CNCTSR) THEN
!             solar flux
            ZMIN(KST:KEND)=0.
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,4,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZMIN,ZDUM,ZDUM,ZDUM)
          ELSEIF(CLP.EQ.CNCUSS.OR.CLP.EQ.CNCVSS.OR.
     &     CLP.EQ.CNCUGW.OR.CLP.EQ.CNCVGW) THEN
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZDUM,ZDUM,ZDUM,ZDUM)
          ELSE
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZDUM,ZDUM,ZDUM,ZDUM)
          ENDIF

        ELSEIF (NXFUFPB.GT.0.AND.JFLD.GT.NPHYFPB+NCFUFPB) THEN

          CLP=CNAMXDS(NFLDFPP(JFLD))
          IF (CLP.EQ.CNXX2T.OR.CLP.EQ.CNXN2T) THEN
            CALL FPMIMAX(JFLD,IADD,KAFPB,KST,KEND,PRPHY,PWLSM,PBUF,
     &       KL0,KFPPHYB,KFPROMA,KFLDFPB,KFPB1)
            IF (NFPCLI.GT.0) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PRPHY(JI,JFLD)+
     &           PDTSGDZ*(PFISO(JI)-PFISI(JI))
              ENDDO
            ENDIF
          ELSEIF (CLP.EQ.CNXLSP.OR.CLP.EQ.CNXCP.OR.
     &     CLP.EQ.CNXLSS.OR.CLP.EQ.CNXCSF) THEN
            ZMIN(KST:KEND)=0.
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,7,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZMIN,ZDUM,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNX2T) THEN
!             Interpolate anomaly T2m-Ts
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.TRUE.,0,KORR2,PFTS,ZNULL,ZNULL,
     &       ZDUM,ZDUM,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNX2RH) THEN
!             Interpolate anomaly HU2m-HUs
            ZMIN(KST:KEND)=0.
            ZMAX(KST:KEND)=1. 
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.TRUE.,6,KORR2,PFHS,ZNULL,ZNULL,
     &       ZMIN,ZMAX,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNXTCC.OR.CLP.EQ.CNXCCC.OR.
     &     CLP.EQ.CNXHCC.OR.CLP.EQ.CNXMCC.OR.CLP.EQ.CNXLCC) THEN
!             Interpolate cloudiness
            ZMIN(KST:KEND)=0.
            ZMAX(KST:KEND)=1.
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZMIN,ZMAX,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNXSSR.OR.CLP.EQ.CNXTSR) THEN
!             solar flux
            ZMIN(KST:KEND)=0.
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,4,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZMIN,ZDUM,ZDUM,ZDUM)
          ELSEIF(CLP.EQ.CNX10U.OR.CLP.EQ.CNX10V.OR.
     &     CLP.EQ.CNX2SH) THEN
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZDUM,ZDUM,ZDUM,ZDUM)
          ELSE 
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &       ZDUM,ZDUM,ZDUM,ZDUM)
          ENDIF

        ENDIF

      ENDDO

      IF (KPHY.GT.0) THEN
        DO JFLD=KPHY+1,KFPPHYB
          DO JI=KST,KEND
            PRPHY(JI,JFLD)=0.                        ! useful ?
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPINTPHY
