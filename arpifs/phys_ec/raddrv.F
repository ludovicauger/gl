      SUBROUTINE RADDRV(KGL1  ,KGL2  ,KWORK  ,PWORK
     &                 ,KPROC ,KGPTOT ,KFLDS ,KBLOCKS
     &                 ,PGELAM ,PGEMU ,PGESLO ,PGECLO ,PGPIN)


      USE YOMDIM   , ONLY : NDGSA    ,NDGENL   ,NFLEVG   ,NPROMA   ,
     &            LGPO3
      USE YOMCT0   , ONLY : LIOGPP   ,LMESSP
      USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
      USE YOERDI   , ONLY : RCARDI
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMSC2   , ONLY : NSTABUF  ,NDIST    ,NDIEND   ,NCIST    ,
     &            NCIEND   ,NBFPSL2  ,NLATPBF  ,NSLB2
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOERAD   , ONLY : NMODE    ,NRPROMA  ,NTSW     ,LEPO3RA
      USE YOMDPHY  , ONLY : NGP
      USE YOMPRAD  , ONLY : NRIMAX   ,NRIMAXT  ,NRIMAXLT
      USE YOMOZODM , ONLY : TOZ2DDM  ,TOZ3DBDM
      USE PTRSLB2  , ONLY : MSLB2T9  ,MSLB2Q9  ,MSLB2O39
      USE PTRGP9   , ONLY : MTRENU9
      USE PTRGPD   , ONLY : MVFITM   ,MVREMTD  ,MVREMTU  ,MVRTRSW

#ifdef DOC
!**** *RADDRV* - Radiation driver routine

!     Purpose.
!     --------
!           The motivation for this routine is primarily to call RADINT.
!        RADINT has been transplanted from CPGLAG/CALLPAR, so as to be 
!        able to resolve the conflict of latitudinal dependency implicit
!        in the interpolation scheme in RADINT and support of any value
!        for NPROMA in CPGLAG.

!**   Interface.
!     ----------
!        *CALL* *RADDRV*

!        Explicit arguments :
!        --------------------
!        PWORK     : work array for FFT
!        KWORK     : dimension of PWORK
!        KPROC     : aid to debug
!        PGPIN     : input grid point array

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SCAN2M and SCAN2MDM.

!     Reference.
!     ----------
!        see documentation for CPGLAG and CALLPAR

!     Author.
!     -------
!        George Mozdzynski  *ECMWF*

!     Modifications.
!     --------------
!      Original : 94-12-5
!      95-08, Ph. Dandin: Ozone and aerosols for FMR (Meteo-France) 
!      96-06-07 JJ Morcrette: Surf. LW and SW radiative properties
!      96-08, Ph. Dandin: I*DIA added for RADDIAG
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PWORK(KWORK)
      REAL PGPIN(NPROMA,KFLDS,KBLOCKS)

!     boundaries

      REAL PGEMU  (MAX(NPROMA,KGPTOT))
      REAL PGELAM (MAX(NPROMA,KGPTOT))
      REAL PGESLO (MAX(NPROMA,KGPTOT))
      REAL PGECLO (MAX(NPROMA,KGPTOT))

!     POINTER BLOCKS

! ZPRE9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE9F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE
! ZDELP9 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS

      REAL ZPRE9  (NPROMA,0:NFLEVG),ZPRE9F (NPROMA,NFLEVG)
      REAL ZPRE9T (KGPTOT,0:NFLEVG),ZPRE9FT(KGPTOT,NFLEVG)

      REAL ZDELP9 (NPROMA,0:NFLEVG+1)
      REAL ZDELP9T(KGPTOT,0:NFLEVG+1)


      LOGICAL LLLAND (NPROMA)
      LOGICAL LLLANDT(KGPTOT)

! ZMU0M : (NPROMA)            ; SOLAR ANGLE (between radiation steps)

      REAL ZMU0M (NPROMA)
      REAL ZMU0MT(KGPTOT)


! - 1D (GEOGRAPHICAL DISTRIBUTION) .

! ZALBD      : DIFFUSE ALBEDO IN THE NTSW SW INTERVALS
! ZALBP      : PARALLEL ALBEDO IN THE NTSW SW INTERVALS

      REAL ZALBD (NPROMA,NTSW)
      REAL ZALBP (NPROMA,NTSW)
      REAL ZALBDT(KGPTOT,NTSW)
      REAL ZALBPT(KGPTOT,NTSW)


! - 2D (1:KLEV) .

! ZNEB       : FRACTIONAL CLOUDINESS FOR RADIATION.
! ZQICE      : SPECIFIC HUMIDITY OF SOLID WATER FOR RADIATION.
! ZQLI       : SPECIFIC HUMIDITY OF LIQUID WATER FOR RADIATION.
! ZQRAI      : SPECIFIC HUMIDITY OF RAIN WATER FOR RADIATION.
! ZRAIT      : RAIN RATE FOR RADIATION.
! ZQSAT      : SPECIFIC HUMIDITY AT SATURATION.
      REAL ZNEB  (NPROMA,NFLEVG),ZQLI  (NPROMA,NFLEVG)
     &  ,  ZQSAT (NPROMA,NFLEVG),ZQICE (NPROMA,NFLEVG)
     &  ,  ZQRAI (NPROMA,NFLEVG),ZRAIT (NPROMA,NFLEVG)
      REAL ZNEBT (KGPTOT,NFLEVG),ZQLIT (KGPTOT,NFLEVG)
     &  ,  ZQSATT(KGPTOT,NFLEVG),ZQICET(KGPTOT,NFLEVG)
     &  ,  ZQRAIT(KGPTOT,NFLEVG),ZRAITT(KGPTOT,NFLEVG)

! - 1D (DIAGNOSTIC) .

! ZEMIR      : MODEL SURFACE LONGWAVE EMISSIVITY OUTSIDE LW WINDOW. 
! ZEMIW      : MODEL SURFACE LONGWAVE WINDOW EMISSIVITY.
! ZEMIT      : MODEL SURFACE LONGWAVE TOTAL EMISSIVITY.
! ZCCC       : CONVECTIVE CLOUD COVER
! ZLCC       : LOW CLOUD COVER
! ZMCC       : MEDIUM CLOUD COVER
! ZHCC       : HIGH CLOUD COVER
! ZTCC       : TOTAL CLOUD COVER

      REAL ZEMIR (NPROMA),ZEMIW (NPROMA),ZEMIT (NPROMA)
      REAL ZEMIRT(KGPTOT),ZEMIWT(KGPTOT),ZEMITT(KGPTOT)

      REAL ZTCC (NPROMA), ZCCC (NPROMA), ZLCC (NPROMA),
     &     ZMCC (NPROMA), ZHCC (NPROMA)
      REAL ZTCCT(KGPTOT), ZCCCT(KGPTOT), ZLCCT(KGPTOT),
     &     ZMCCT(KGPTOT), ZHCCT(KGPTOT)

! - 2D (0:KLEV) FLUXES .

! ZFRSO      : SHORTWAVE RADIATIVE FLUX.
! ZFRTH      : LONGWAVE RADIATIVE FLUX.

      REAL ZFRSO (NPROMA,0:NFLEVG) ,ZFRTH (NPROMA,0:NFLEVG)
      REAL ZFRSOT(KGPTOT,0:NFLEVG) ,ZFRTHT(KGPTOT,0:NFLEVG)


! - 2D (0:1)
! ZFRSOC     : SHORTWAVE CLEAR SKY RADIATIVE FLUX
! ZFRTHC     : LONGWAVE CLEAR SKY RADIATIVE FLUX

      REAL ZFRSOC (NPROMA,0:1),ZFRTHC (NPROMA,0:1)
      REAL ZFRSOCT(KGPTOT,0:1),ZFRTHCT(KGPTOT,0:1)


! Arrays passed between RADINT and RADDIAG

! ZTH        : HALF LEVEL TEMPERATURE
! ZCTRSO     : CLEAR-SKY SHORTWAVE TRANSMISSIVITY
! ZCEMTR     : CLEAR-SKY NET LONGWAVE EMISSIVITY

      REAL ZTH (NPROMA,NFLEVG+1)
      REAL ZTHT(KGPTOT,NFLEVG+1)

      REAL ZCTRSO (NPROMA,2),ZCEMTR (NPROMA,2)
      REAL ZCTRSOT(KGPTOT,2),ZCEMTRT(KGPTOT,2)

! ZTRENU9    : SURFACE TEMPERATURE (PTS)
! ZVFITM     : LAND-SEA MASK (PSLM)
! ZVREMTD    : TOTAL DOWNWARD LONGWAVE EMISSIVITY (EMTD)
! ZVREMTU    : TOTAL UPWARD   LONGWAVE EMISSIVITY (EMTU)
! ZVRTRSW    : TOTAL SHORTWAVE TRANSMISSIVITY (PTRSO)
! Z2Q9       : SPECIFIC HUMIDITY PA/PA (PQ)
! Z2T9       : FULL LEVEL TEMPERATURE (PT)
! Z2O39      : FULL LEVEL PROGNOSTIC OZONE MIXING RATIO (ECMWF)

      REAL ZTRENU9 (NPROMA)
      REAL ZTRENU9T(KGPTOT)
      REAL ZVFITM  (NPROMA)
      REAL ZVFITMT (KGPTOT)
      REAL ZVREMTD (NPROMA,NFLEVG+1)
      REAL ZVREMTDT(KGPTOT,NFLEVG+1)
      REAL ZVREMTU (NPROMA,NFLEVG+1)
      REAL ZVREMTUT(KGPTOT,NFLEVG+1)
      REAL ZVRTRSW (NPROMA,NFLEVG+1)
      REAL ZVRTRSWT(KGPTOT,NFLEVG+1)
      REAL Z2Q9    (NPROMA,NFLEVG)
      REAL Z2Q9T   (KGPTOT,NFLEVG)
      REAL Z2T9    (NPROMA,NFLEVG)
      REAL Z2T9T   (KGPTOT,NFLEVG)
      REAL Z2O39T  (KGPTOT,NFLEVG)
      REAL ZTRSODT (KGPTOT)

      REAL ZTRSOD  (NPROMA)
      REAL ZGP (NPROMA,NGP)

!                 LOCAL ARRAYS FROM METEO-FRANCE PHYSICS PACKAGE
!                 ----------------------------------------------

! ZQO3   ; OZONE MIXING RATIO (MASS)
! ZAER   ; AEROSOLS DISTRIBUTIONS
      REAL ZQO3(NPROMA,NFLEVG)
      REAL ZAER(NPROMA,NFLEVG,5)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "mfindbuf.h"
      END INTERFACE

!  Initialisation

!      print *,' Enter RADDRV '

      DO JLEV=1,NFLEVG
        DO JLON=1,NPROMA
          ZQO3(JLON,JLEV) = 0.
        ENDDO
      ENDDO  
      DO JCHA=1,5
        DO JLEV=1,NFLEVG
          DO JLON=1,NPROMA
            ZAER(JLON,JLEV,JCHA)=0.
          ENDDO  
        ENDDO
      ENDDO  

      IF (LMESSP) THEN
        IGPTOT=NGPTOT
      ELSE
        IGPTOT=NPROMA
      ENDIF
      IPCT=NLATPBF(KGL1)


!  Perform Computations on Fine Grid



      IF( LMESSP )THEN

        IBLOCK=1
        DO JSTGLO=1,NGPTOT,NPROMA
          IST =1
          IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IGL1=0
          IGL2=0
!      print *,' RADDRV just before RADCFG LMESSP '
          CALL RADCFG(IST    ,IEND   ,IGL1 ,IGL2 , KPROC
     &     ,JSTGLO ,IPCT ,KFLDS, KBLOCKS
     &     ,LLLAND
     &     ,ZGP    ,PGPIN(1,1,IBLOCK)
     &     ,ZALBD  ,ZALBP  ,ZPRE9  ,ZPRE9F ,ZNEB
     &     ,ZCCC   ,ZHCC   ,ZLCC   ,ZMCC   ,ZTCC
     &     ,PGELAM(JSTGLO)
     &     ,ZDELP9 ,ZEMIR  ,ZEMIW ,ZEMIT
     &     ,PGEMU(JSTGLO)  ,ZMU0M ,ZQSAT
     &     ,ZQICE  ,ZQLI   ,ZQRAI ,ZRAIT
     &     )
          DO JL=IST,IEND
            LLLANDT (JSTGLO+JL-1)  =LLLAND(JL)
            ZCCCT   (JSTGLO+JL-1)  =ZCCC  (JL)
            ZHCCT   (JSTGLO+JL-1)  =ZHCC  (JL)
            ZLCCT   (JSTGLO+JL-1)  =ZLCC  (JL)
            ZMCCT   (JSTGLO+JL-1)  =ZMCC  (JL)
            ZTCCT   (JSTGLO+JL-1)  =ZTCC  (JL)
            ZEMIRT  (JSTGLO+JL-1)  =ZEMIR (JL)
            ZEMIWT  (JSTGLO+JL-1)  =ZEMIW (JL)
            ZEMITT  (JSTGLO+JL-1)  =ZEMIT (JL)
            ZMU0MT  (JSTGLO+JL-1)  =ZMU0M (JL)
            ZTRENU9T(JSTGLO+JL-1)  =ZGP(JL,MTRENU9)
            ZVFITMT (JSTGLO+JL-1)  =ZGP(JL,MVFITM)
          ENDDO
          DO JSW=1,NTSW
            DO JL=IST,IEND
              ZALBDT  (JSTGLO+JL-1,JSW)  =ZALBD (JL,JSW)
              ZALBPT  (JSTGLO+JL-1,JSW)  =ZALBP (JL,JSW)
            ENDDO
          ENDDO
          DO JK=0,NFLEVG
            DO JL=IST,IEND
              ZPRE9T  (JSTGLO+JL-1,JK)=ZPRE9 (JL,JK)
            ENDDO
          ENDDO
          DO JK=1,NFLEVG
            DO JL=IST,IEND
              ZPRE9FT (JSTGLO+JL-1,JK)=ZPRE9F(JL,JK)
              ZNEBT   (JSTGLO+JL-1,JK)=ZNEB  (JL,JK)
              ZQSATT  (JSTGLO+JL-1,JK)=ZQSAT (JL,JK)
              ZQICET  (JSTGLO+JL-1,JK)=ZQICE (JL,JK)
              ZQLIT   (JSTGLO+JL-1,JK)=ZQLI  (JL,JK)
              ZQRAIT  (JSTGLO+JL-1,JK)=ZQRAI (JL,JK)
              ZRAITT  (JSTGLO+JL-1,JK)=ZRAIT (JL,JK)
              Z2Q9T   (JSTGLO+JL-1,JK)=PGPIN(JL,MSLB2Q9+JK-1,IBLOCK)
              Z2T9T   (JSTGLO+JL-1,JK)=PGPIN(JL,MSLB2T9+JK-1,IBLOCK)
              IF(LGPO3.AND.LEPO3RA) THEN
                Z2O39T  (JSTGLO+JL-1,JK)=PGPIN(JL,MSLB2O39+JK-1,IBLOCK)
              ENDIF
            ENDDO
          ENDDO
          DO JK=0,NFLEVG+1
            DO JL=IST,IEND
              ZDELP9T (JSTGLO+JL-1,JK)=ZDELP9(JL,JK)
            ENDDO
          ENDDO
          DO JK=1,NFLEVG+1
            DO JL=IST,IEND
              ZVREMTDT(JSTGLO+JL-1,JK)=ZGP(JL,MVREMTD+JK-1)
              ZVREMTUT(JSTGLO+JL-1,JK)=ZGP(JL,MVREMTU+JK-1)
              ZVRTRSWT(JSTGLO+JL-1,JK)=ZGP(JL,MVRTRSW+JK-1)
            ENDDO
          ENDDO

          IBLOCK=IBLOCK+1
        ENDDO

      ELSE

        IST=-999
        IEND=-999
        ISTGLO=1
!      print *,' RADDRV just before RADCFG .NOT.LMESSP '
        CALL RADCFG(IST    ,IEND   ,KGL1 ,KGL2 , KPROC
     &   ,ISTGLO ,IPCT ,KFLDS, KBLOCKS
     &   ,LLLAND
     &   ,ZGP    ,PGPIN
     &   ,ZALBD  ,ZALBP  ,ZPRE9  ,ZPRE9F ,ZNEB
     &   ,ZCCC   ,ZHCC   ,ZLCC   ,ZMCC   ,ZTCC
     &   ,PGELAM
     &   ,ZDELP9 ,ZEMIR  ,ZEMIW  ,ZEMIT
     &   ,PGEMU  ,ZMU0M  ,ZQSAT
     &   ,ZQICE  ,ZQLI   ,ZQRAI  ,ZRAIT 
     &   )
        IST =NDIST(KGL1)
        IEND=NDIEND(KGL2)
        DO JL=IST,IEND
          ZTRENU9(JL)  =ZGP(JL,MTRENU9)
          ZVFITM (JL)  =ZGP(JL,MVFITM)
        ENDDO
        DO JK=1,NFLEVG+1
          DO JL=IST,IEND
            ZVREMTD(JL,JK)=ZGP(JL,MVREMTD+JK-1)
            ZVREMTU(JL,JK)=ZGP(JL,MVREMTU+JK-1)
            ZVRTRSW(JL,JK)=ZGP(JL,MVRTRSW+JK-1)
          ENDDO
        ENDDO

      ENDIF




!  FULL RADIATION COMPUTATIONS


      IF( LMESSP )THEN
        IST =1
        IEND=NGPTOT
        ISPROMA=MAX(NRIMAXT,NRIMAXLT)
        IGL1=1
        IGL2=NDGENL
!        print *,' RADDRV just before RADINT LMESSP '
        CALL RADINT
     &    (IST     ,IEND    ,IGL1    ,IGL2    ,NGPTOT
     &    ,1       ,NFLEVG  ,NRPROMA ,ISPROMA ,NMODE  
     &    ,LLLANDT
     &    ,ZALBDT  ,ZALBPT  ,ZPRE9T  ,ZPRE9FT ,RCARDI ,ZNEBT
     &    ,ZQO3    ,ZAER
     &    ,PGECLO  ,PGESLO
     &    ,ZDELP9T(1,1)     ,ZEMIRT  ,ZEMIWT  
     &    ,PGEMU   ,ZMU0MT  ,Z2Q9T
     &    ,ZQSATT  ,ZQICET  ,ZQLIT   ,ZQRAIT  ,ZRAITT
     &    ,ZVFITMT ,Z2T9T   ,Z2O39T
     &    ,ZTRENU9T         ,PWORK   ,KWORK
     &    ,ZVREMTDT,ZVREMTUT,ZVRTRSWT
! FLUX OUTPUTS
     &    ,ZEMITT  ,ZTHT    ,ZCTRSOT ,ZCEMTRT ,ZTRSODT
     &    )

      ELSE

        IB2=MFINDBUF(IPCT,NBFPSL2,NSLB2)
        ISPROMA=0
        DO JGL=KGL1,KGL2
          ISPROMA=ISPROMA+NRIMAX(JGL,1)
        ENDDO
        IST=0
        IEND=0

!        print *,' RADDRV just before RADINT .NOT.LMESSP '
        CALL RADINT
     &    (IST    ,IEND   ,KGL1    ,KGL2    ,NPROMA
     &    ,1      ,NFLEVG ,NRPROMA ,ISPROMA ,NMODE 
     &    ,LLLAND 
     &    ,ZALBD  ,ZALBP  ,ZPRE9   ,ZPRE9F  ,RCARDI ,ZNEB 
     &    ,ZQO3   ,ZAER
     &    ,PGECLO ,PGESLO
     &    ,ZDELP9 (1,1)   ,ZEMIR   ,ZEMIW  
     &    ,PGEMU  ,ZMU0M  ,PGPIN(1,MSLB2Q9,IB2) 
     &    ,ZQSAT  ,ZQICE  ,ZQLI   ,ZQRAI   ,ZRAIT
     &    ,ZVFITM ,PGPIN(1,MSLB2T9,IB2)    ,PGPIN(1,MSLB2O39,IB2) 
     &    ,ZTRENU9        ,PWORK   ,KWORK
     &    ,ZVREMTD,ZVREMTU,ZVRTRSW
! FLUX OUTPUTS
     &    ,ZEMIT  ,ZTH    ,ZCTRSO  ,ZCEMTR ,ZTRSOD
     &    )

        IF(.NOT.LMESSP) THEN
!           fill in wrap-round points
          DO JGL=KGL1,KGL2
            ISTA=NSTABUF(JGL)
            IDLON=NLOEN(JGL)
            ZCTRSO(ISTA,1)=ZCTRSO(ISTA+IDLON,1)
            ZCTRSO(ISTA+IDLON+1,1)=ZCTRSO(ISTA+1,1)
            ZCTRSO(ISTA+IDLON+2,1)=ZCTRSO(ISTA+2,1)
            ZCTRSO(ISTA,2)        =ZCTRSO(ISTA+IDLON,2)
            ZCTRSO(ISTA+IDLON+1,2)=ZCTRSO(ISTA+1,2)
            ZCTRSO(ISTA+IDLON+2,2)=ZCTRSO(ISTA+2,2)
            ZCEMTR(ISTA,1)        =ZCEMTR(ISTA+IDLON,1)
            ZCEMTR(ISTA+IDLON+1,1)=ZCEMTR(ISTA+1,1)
            ZCEMTR(ISTA+IDLON+2,1)=ZCEMTR(ISTA+2,1)
            ZCEMTR(ISTA,2)        =ZCEMTR(ISTA+IDLON,2)
            ZCEMTR(ISTA+IDLON+1,2)=ZCEMTR(ISTA+1,2)
            ZCEMTR(ISTA+IDLON+2,2)=ZCEMTR(ISTA+2,2)
            ZTRSOD(ISTA)          =ZTRSOD(ISTA+IDLON)
            ZTRSOD(ISTA+IDLON+1)  =ZTRSOD(ISTA+1)
            ZTRSOD(ISTA+IDLON+2)  =ZTRSOD(ISTA+2)
          ENDDO
        ENDIF
      ENDIF



!  PERFORM RADIATION DIAGNOSTICS


      IIDIA=0
      IFDIA=0
      IF( LMESSP )THEN
        IGL1=1
        IGL2=NDGENL
!        print *,' RADDRV just before RADDIAG LMESSP '
        CALL RADDIAG
     &    (IIDIA   ,IFDIA   ,IGL1    ,IGL2    ,NGPTOT  ,NFLEVG
     &    ,LLLANDT
     &    ,ZALBDT  ,ZALBPT  ,ZPRE9T  ,ZPRE9FT ,ZNEBT
     &    ,ZCCCT   ,ZHCCT   ,ZLCCT   ,ZMCCT   ,ZTCCT
     &    ,ZDELP9T(1,1)     ,ZEMIRT  ,ZEMIWT  ,ZEMITT
     &    ,PGEMU   ,ZMU0MT  ,ZVFITMT
     &    ,Z2T9T   ,ZTRENU9T,ZQICET  ,ZQLIT   ,ZQRAIT, ZRAITT
     &    ,ZVREMTDT,ZVREMTUT,ZVRTRSWT
     &    ,ZFRTHCT ,ZFRTHT  ,ZFRSOCT ,ZFRSOT  ,ZTHT  , ZCTRSOT, ZCEMTRT
     &    )
      ELSE
!        print *,' RADDRV just before RADDIAG .NOT.LMESSP '
        CALL RADDIAG
     &    (IIDIA   ,IFDIA   ,KGL1    ,KGL2    ,NPROMA  ,NFLEVG
     &    ,LLLAND 
     &    ,ZALBD   ,ZALBP   ,ZPRE9   ,ZPRE9F  ,ZNEB 
     &    ,ZCCC    ,ZHCC    ,ZLCC    ,ZMCC    ,ZTCC 
     &    ,ZDELP9 (1,1)     ,ZEMIR   ,ZEMIW   ,ZEMIT
     &    ,PGEMU   ,ZMU0M   ,ZVFITM
     &    ,PGPIN(1,MSLB2T9,IB2)
     &    ,ZTRENU9 ,ZQICE   ,ZQLI    ,ZQRAI   ,ZRAIT
     &    ,ZVREMTD ,ZVREMTU ,ZVRTRSW
     &    ,ZFRTHC  ,ZFRTH   ,ZFRSOC  ,ZFRSO   ,ZTH  , ZCTRSO, ZCEMTR 
     &    )
      ENDIF




!  WRITE OUT GRIDPOINT ARRAY TO WORK FILE



      DO JSTGLO=1,IGPTOT,NPROMA
        IF( LMESSP )THEN
          ISTC =1
          IENDC=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IST=ISTC
          IEND=IENDC
        ELSE  
          IST =NDIST(KGL1)
          IEND=NDIEND(KGL2)
          ISTC =NCIST(KGL1)
          IENDC=NCIEND(KGL2)
        ENDIF  

        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &    GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &    ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)

        DO JK=1,NFLEVG+1
          DO JL=IST,IEND
            IF(LMESSP) THEN
              ZGP(JL,MVREMTD+JK-1)=ZVREMTDT(JSTGLO+JL-1,JK)
              ZGP(JL,MVREMTU+JK-1)=ZVREMTUT(JSTGLO+JL-1,JK)
              ZGP(JL,MVRTRSW+JK-1)=ZVRTRSWT(JSTGLO+JL-1,JK)
            ELSE
              ZGP(JL,MVREMTD+JK-1)=ZVREMTD(JL,JK)
              ZGP(JL,MVREMTU+JK-1)=ZVREMTU(JL,JK)
              ZGP(JL,MVRTRSW+JK-1)=ZVRTRSW(JL,JK)
            ENDIF
          ENDDO
        ENDDO
        DO JL=IST,IEND
          IF(LMESSP) THEN
            ZGP(JL,MVREMTU+NFLEVG-4)=ZCEMTRT(JSTGLO+JL-1,1)
            ZGP(JL,MVREMTU+NFLEVG-3)=ZCEMTRT(JSTGLO+JL-1,2)
            ZGP(JL,MVREMTU+NFLEVG-2)=ZCTRSOT(JSTGLO+JL-1,1)
            ZGP(JL,MVREMTU+NFLEVG-1)=ZCTRSOT(JSTGLO+JL-1,2)
            ZGP(JL,MVREMTU+NFLEVG  )=ZTRSODT(JSTGLO+JL-1)
          ELSE
            ZGP(JL,MVREMTU+NFLEVG-4)=ZCEMTR(JL,1)
            ZGP(JL,MVREMTU+NFLEVG-3)=ZCEMTR(JL,2)
            ZGP(JL,MVREMTU+NFLEVG-2)=ZCTRSO(JL,1)
            ZGP(JL,MVREMTU+NFLEVG-1)=ZCTRSO(JL,2)
            ZGP(JL,MVREMTU+NFLEVG  )=ZTRSOD(JL)
          ENDIF
        ENDDO

        CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &    GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &    ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)

      ENDDO

      RETURN
      END SUBROUTINE RADDRV
