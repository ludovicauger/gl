      SUBROUTINE FPINTPHY(KORR2,KPHY,KAFPB,KST,KEND,PRPHY,PWSTD,PWLSM,
     &                 PBUF,KL0,KITM,KFPPHYB,
     &                 KFPROMA,KFLDFPB,KFPB1,PFTS,PFHS,PFDOU,PFDOV,
     &                 PFDOG,PFISI,PFISO,PDTSGDZ,PLSMO,
     &                 PCSTO,PCSWO,PSDO,PDSTO,PDSWO,
     &                 PALBO,PEMIO,PDEVO,PVEGO,PGZ0O,PANIO,PDIRO,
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
     &            CNXTSR
      USE YOMFPC   , ONLY : CFPFMT   ,NFPCLI   ,WSXO     ,WDXO
      USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE PTRFP4   , ONLY : NFLDFPP
      USE YOMCST   , ONLY : RPI      ,RG       ,RTT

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
!        Variables KORR2,KPHY,KITM,KFPPHYB,KFLDFPB,KFPB1,PDTSGDZ are DM-global.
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
!         KITM   : =1 in interpolation with land-sea mask ; =0 otherwise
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
!         PROT   : direction of north pole in output system
!         PFACT  : Module of orography orientation

!        OUTPUT:
!         PRPHY  : output row for physics

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below. 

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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      INTEGER,INTENT(IN) :: KORR2,KPHY,KAFPB,KST,KEND
      REAL,INTENT(IN) :: PDTSGDZ
      INTEGER,INTENT(IN) :: KFPPHYB,KFPROMA,KFLDFPB,KFPB1
      REAL,INTENT(IN) :: PWSTD(KFPROMA,12), PWLSM(KFPROMA,12)
      INTEGER,INTENT(IN) :: KITM(KFPPHYB)
      REAL,INTENT(IN) :: PBUF(KAFPB*KFLDFPB*KFPB1)
      INTEGER,INTENT(IN) :: KL0(KFPROMA,0:3)
      REAL,INTENT(IN) :: PFTS(KFPROMA), PFHS(KFPROMA), PROT(KFPROMA)
      REAL,INTENT(IN) :: PFDOU(KFPROMA), PFDOV(KFPROMA),PFDOG(KFPROMA)
      REAL,INTENT(IN) :: PFACT(KFPROMA)
      REAL,INTENT(IN) :: PLSMO(KFPROMA), PFISI(KFPROMA), PFISO(KFPROMA)
      REAL,INTENT(IN) :: PCSTO(KFPROMA), PCSWO(KFPROMA), PSDO (KFPROMA)
      REAL,INTENT(IN) :: PDSTO(KFPROMA), PDSWO(KFPROMA), PDIRO(KFPROMA)
      REAL,INTENT(IN) :: PALBO(KFPROMA), PEMIO(KFPROMA), PDEVO(KFPROMA)
      REAL,INTENT(IN) :: PVEGO(KFPROMA), PGZ0O(KFPROMA), PANIO(KFPROMA)
!     OUTPUT:
      REAL,INTENT(OUT) :: PRPHY(KFPROMA,KFPPHYB)
!     LOCAL:
      CHARACTER*16 CLP
      REAL ZNULL(KFPROMA), ZDT  (KFPROMA)
      REAL ZX   (KFPROMA), Z2ALPHA(KFPROMA)

!     ------------------------------------------------------------------

!*       1. PHYSICS
!           -------

      DO JI=KST,KEND
        ZNULL(JI)=0.
      ENDDO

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
!               Interpolate Ts ( don't do altitude correction if KORR2=1) 
              IF (KORR2.EQ.1) THEN 
                CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &           PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &           KFPB1,.FALSE.,0,KORR2,ZDT,ZNULL,ZNULL,
     &           ZDUM,ZDUM,ZDUM,ZDUM)
              ELSEIF (KORR2.EQ.2) THEN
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
     &         ZDUM,ZDUM,1.,ZDUM)
            ELSEIF (NFPCLI.GE.2) THEN
!                Interpolate anomaly of Tp-T*
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.TRUE.,1,KORR2,PDSTO,PFTS,PLSMO,
     &         ZDUM,ZDUM,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSTL1) THEN
!             ECMWF extra fields
            IF (NFPCLI.LE.1) THEN
!                Interpolate STL1
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,PFTS,PFTS,PLSMO,
     &         ZDUM,ZDUM,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSTL2) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate STL2
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,PFTS,PFTS,PLSMO,
     &         ZDUM,ZDUM,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSTL3) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate STL3
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,PFTS,PFTS,PLSMO,
     &         ZDUM,ZDUM,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSTL4) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate STL4
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,PFTS,PFTS,PLSMO,
     &         ZDUM,ZDUM,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSSW) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate Ws/Wsmax
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,3,KORR2,ZNULL,ZNULL,PLSMO,
     &         0.,1.,WSXO,ZDUM)
            ELSE
!                Interpolate anomaly of Ws/Wsmax
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.TRUE.,3,KORR2,PCSWO,ZNULL,PLSMO,
     &         0.,1.,WSXO,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSRC) THEN
!             ECMWF extra fields
            IF (NFPCLI.LE.1) THEN
!                Interpolate soil reservoir contents 
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,1,KORR2,ZNULL,ZNULL,PLSMO,
     &         0.,1.,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNDSW) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate Wd/Wdmax
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,3,KORR2,ZNULL,ZNULL,PLSMO,
     &         0.,1.,WDXO,ZDUM)
            ELSE
!                Interpolate anomaly of Wd/Wdmax
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.TRUE.,3,KORR2,PDSWO,ZNULL,PLSMO,
     &         0.,1.,WDXO,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSWL1) THEN
!             ECMWF extra fields
            IF (NFPCLI.LE.1) THEN
!                Interpolate SWL1
              ZMIN=0.
              ZD=0.07
              ZMAX=0.472*ZD*1000.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,2,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSWL2) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate SWL2
              ZMIN=0.
              ZD=0.21
              ZMAX=0.472*ZD*1000.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,2,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSWL3) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate SWL3
              ZMIN=0.
              ZD=0.72
              ZMAX=0.472*ZD*1000.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,2,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSWL4) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate SWL4
              ZMIN=0.
              ZD=1.89
              ZMAX=0.472*ZD*1000.
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,2,KORR2,ZNULL,ZNULL,PLSMO,
     &         ZMIN,ZMAX,1.,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNASQ) THEN
            IF (NFPCLI.LE.1) THEN
!                Interpolate apparent surface humidity
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,PLSMO,
     &         0.,1.,1.,ZDUM)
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
     &         PLSMO,ZDUMM,ZDUM,1.,RTT)
            ELSE
!                Interpolate snow cover anomaly
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.TRUE.,2,KORR2,PSDO,PFTS,PLSMO,
     &         ZDUMM,ZDUM,1.,RTT)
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
              ZALBMIN=0.07
              ZALBMAX=0.8
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZALBMIN,ZALBMAX,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNEMIS) THEN
            IF (NFPCLI.GE.2) THEN
!                Copy Emissivity from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PEMIO(JI)
              ENDDO
            ELSE
!                interpolate
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &         0.,1.,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSDOG) THEN
            IF (NFPCLI.GE.2) THEN
!                Copy standard deviation of orography from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PDEVO(JI)
              ENDDO
            ELSE
!                interpolate
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,4,KORR2,ZNULL,ZNULL,ZNULL,
     &         0.,ZDUM,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNVEG) THEN
            IF (NFPCLI.GE.2) THEN
!                Copy Vegetation from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PVEGO(JI)
              ENDDO
            ELSE
!                interpolate
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &         0.,1.,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNSR) THEN
            IF (NFPCLI.GE.2) THEN
!                Copy roughness lenth*g from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PGZ0O(JI)
              ENDDO
            ELSE
!                interpolate
              ZLIMIN= 0.001*RG
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,4,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZLIMIN,ZDUM,ZDUM,ZDUM)
            ENDIF
          ELSEIF (CLP.EQ.CNACOT) THEN
            IF (NFPCLI.GE.2) THEN
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PANIO(JI)
              ENDDO
            ELSEIF (CFPFMT.EQ.'MODEL') THEN
!                No "interpolation" ==> no convolution/deconvolution
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &         0.,1.,ZDUM,ZDUM)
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
            ELSEIF (CFPFMT.EQ.'MODEL') THEN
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
          ELSEIF (CLP.EQ.CNLSM) THEN
            IF (NFPCLI.GE.1) THEN
!                Copy Land-sea mask from climatology
              DO JI=KST,KEND
                PRPHY(JI,JFLD)=PLSMO(JI)
              ENDDO
            ELSE
!                interpolate
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,5,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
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
            IF (KITM(JFLD).EQ.0) THEN
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ENDIF
          ENDIF

        ELSEIF (NCFUFPB.GT.0.AND.
     &        JFLD.GT.NPHYFPB.AND.JFLD.LE.NPHYFPB+NCFUFPB) THEN

          CLP=CNAMCDS(NFLDFPP(JFLD))
          IF (CLP.EQ.CNCLSP.OR.CLP.EQ.CNCCP.OR.
     &     CLP.EQ.CNCLSS.OR.CLP.EQ.CNCCSF) THEN
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,7,KORR2,ZNULL,ZNULL,ZNULL,
     &       0.,ZDUM,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNCSSR.OR.CLP.EQ.CNCTSR) THEN
!             solar flux
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,4,KORR2,ZNULL,ZNULL,ZNULL,
     &       0.,ZDUM,ZDUM,ZDUM)
          ELSE
            IF (KITM(JFLD).EQ.0) THEN
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ENDIF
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
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,7,KORR2,ZNULL,ZNULL,ZNULL,
     &       0.,ZDUM,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNX2T) THEN
!             Interpolate anomaly T2m-Ts
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.TRUE.,0,KORR2,PFTS,ZNULL,ZNULL,
     &       ZDUM,ZDUM,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNX2RH) THEN
!             Interpolate anomaly HU2m-HUs
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.TRUE.,6,KORR2,PFHS,ZNULL,ZNULL,
     &       0.,1.,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNXTCC.OR.CLP.EQ.CNXCCC.OR.
     &     CLP.EQ.CNXHCC.OR.CLP.EQ.CNXMCC.OR.CLP.EQ.CNXLCC) THEN
!             Interpolate cloudiness
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,6,KORR2,ZNULL,ZNULL,ZNULL,
     &       0.,1.,ZDUM,ZDUM)
          ELSEIF (CLP.EQ.CNXSSR.OR.CLP.EQ.CNXTSR) THEN
!             solar flux
            CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &       PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &       KFPB1,.FALSE.,4,KORR2,ZNULL,ZNULL,ZNULL,
     &       0.,ZDUM,ZDUM,ZDUM)
          ELSE
            IF (KITM(JFLD).EQ.0) THEN
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWSTD,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ELSE
              CALL FPINT12(JFLD,IADD,KAFPB,KST,KEND,PRPHY,
     &         PWLSM,PBUF,KL0,KFPPHYB,KFPROMA,KFLDFPB,
     &         KFPB1,.FALSE.,0,KORR2,ZNULL,ZNULL,ZNULL,
     &         ZDUM,ZDUM,ZDUM,ZDUM)
            ENDIF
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
