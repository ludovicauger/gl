      SUBROUTINE CPGLAGAD (CDCONF,KGL1,KGL2,KNUMB,KSTGLO,
     & PB2,
     & PRCORI,PGEMU,PGELAM,PGESLO,PGECLO,PGM,POROG,
     & PGNORDL,PGNORDM,PGSQM2,PCOLON,PSILON,
     & PUT1,PVT1,PTT1,PQT1,PO3T1,PSVT1,PSPT1)


      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDGUN    ,NDGUX    ,
     &            NFLEVG   ,NFPASS   ,NPROMA   ,LSPO3
      USE YOMCT0   , ONLY : NSTART   ,LMLTSK   ,LIOGPP   ,LIOGP5   ,
     &            LSLAG    ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : NLOSP    ,TDT
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMRIP   , ONLY : RIP0     ,RCODEC   ,RSIDEC   ,RCOVSR   ,
     &            RSIVSR
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP  ,NIOGP5   ,
     &            NPCKFGP5 ,NEXPBGP5
      USE YOMIOP   , ONLY : NG3D95   ,NG3P95   ,NG3S95   ,NG2D95
      USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NBFPSL1  ,
     &            NBFPSL2  ,NLATPBF  ,NLOCKSL1 ,NLOCKSL2 ,NSLWIDE  ,
     &            NSLB1    ,NSLB2    ,NFLDSLB2 ,NSLB1EV  ,NSLB2EV
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMPHY2  , ONLY : TSPHY
      USE YOMPHY3  , ONLY : RII0
      USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
      USE YOERIP   , ONLY : RCODECM  ,RSIDECM  ,RCOVSRM  ,RSIVSRM
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NGP5     ,NVXP     ,
     &            NVXP2    ,NCSS     ,NCXP     ,NVRADF   ,NVEXTR   ,
     &            NVXTR2   ,NCEXTR
      USE YOMGP5B  , ONLY : NLENGP5B ,GP5BUF   ,NSTAGP5B
      USE YOEPHLI  , ONLY : LPHYLIN
      USE YOPHNC   , ONLY : LETRAJP
      USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,
     &            MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,MSLB2SV1 ,
     &            MSLB2SP1 ,MSLB2U9  ,MSLB2V9  ,MSLB2T9  ,MSLB2Q9  ,
     &            MSLB2O39 ,MSLB2L9  ,MSLB2I9  ,MSLB2A9  ,MSLB2SP9 ,
     &            MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2SPSI,MSLB2VVEL
      USE PTRGP0   , ONLY : MGP0
      USE PTRGP9   , ONLY : MGP9     ,MTSLNU9  ,MQLINU9  ,MFSNNU9  ,
     &            MTRENU9  ,MWRENU9
      USE PTRGP1   , ONLY : MTRENU1
      USE PTRGPD   , ONLY : MVFASQ   ,MVNACPR  ,MVDIEWSS ,MVDINSSS ,
     &            MVDISSHF ,MVDIE    ,MVDZ0F   ,MVDLZ0H
      USE PTRGPD5  , ONLY : MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,MVFGETRL5,
     &            MVFITM5  ,MVFVEG5  ,MVFVRLAN5,MVFVRLDI5,MVFSIG5  ,
     &            MVFLZ0H5

#ifdef DOC
!**** *CPGLAGAD* - Grid point calculations lagged part.adjoint.

!     Purpose.
!     --------
!           Grid point calculations lagged part.AD

!**   Interface.
!     ----------
!        *CALL* *CPGLAGAD(...)*

!        Explicit arguments :
!        --------------------
!        CDCONF    : configuration of work
!        KGL1,KGL2 : first and last latitude of computations
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : Global offset for surface fields
!        PGM       : map factor      (input)
!        PUT1      : u at time t+dt
!        PVT1      : v at time t+dt
!        PTT1      : T at time t+dt
!        PQT1      : Q at time t+dt
!        PO3T1     : ozone at time t+dt
!        PSVT1     : passiv scalar var at time t+dt
!        PSPT1     : surface pressure variable at time t+dt

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SCAN2MAD.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-04-08
!      L.Isaksen: 96-02-20 Message Passing option added
!      J.F. Mahfouf: 97-02-24 Call to E.C.M.W.F. linear physics
!      E.Holm   : 98-01-14 Ozone included
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      CHARACTER*1 CDCONF
      REAL PB2    (NPROMA,NFLDSLB2,NSLB2)
      REAL PRCORI (NPROMA)
      REAL PGEMU  (NPROMA)
      REAL PGELAM (NPROMA)
      REAL PGESLO (NPROMA)
      REAL PGECLO (NPROMA)
      REAL PGM    (NPROMA)
      REAL POROG  (NPROMA)
      REAL PGNORDL(NPROMA)
      REAL PGNORDM(NPROMA)
      REAL PGSQM2 (NPROMA)
      REAL PCOLON (NPROMA)
      REAL PSILON (NPROMA)
      REAL PUT1 (NPROMA,NFLEVG)
      REAL PVT1 (NPROMA,NFLEVG)
      REAL PTT1 (NPROMA,NFLEVG)
      REAL PQT1 (NPROMA,NFLEVG)
      REAL PO3T1(NPROMA,NFLEVG)
      REAL PSVT1(NPROMA,NFLEVG,NFPASS)
      REAL PSPT1(NPROMA)

!     POINTER BLOCKS

! ZPRE9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE9F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

      REAL ZPRE9(NPROMA,0:NFLEVG),ZPRE9F(NPROMA,NFLEVG)

! ZPRE95 : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE (TRAJECTORY)
! ZPREF95 :(NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE (TRAJECTORY)

      REAL ZPRE95(NPROMA,0:NFLEVG),ZPREF95(NPROMA,NFLEVG)

! ZDELP9 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP9: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR9 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH9 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR9 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE9 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE
! ZRPP9  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

      REAL ZDELP9(NPROMA,0:NFLEVG+1),ZRDELP9(NPROMA,NFLEVG)
      REAL ZLNPR9(NPROMA,  NFLEVG  ),ZALPH9 (NPROMA,NFLEVG)
      REAL ZDUM  (NPROMA,  NFLEVG  ),ZRTGR9 (NPROMA,NFLEVG)
      REAL ZRPRE9(NPROMA,  NFLEVG  ),ZRPP9  (NPROMA,NFLEVG)  

! ZDELP95 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS (T.)
! ZRDELP95: (NPROMA,  NFLEVG  )   ; THEIR INVERSE (T.)
! ZLNPR95 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE (T.)
! ZALPH95 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS (T.)
! ZRTGR95 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM (T.)
! ZRPRE95 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE (T.)
! ZRPP95  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1) (T.)

      REAL ZDELP95(NPROMA,0:NFLEVG+1),ZRDELP95(NPROMA,NFLEVG)
      REAL ZLNPR95(NPROMA,  NFLEVG  ),ZALPH95 (NPROMA,NFLEVG)
      REAL ZRPRE95(NPROMA,  NFLEVG  ),ZRPP95  (NPROMA,NFLEVG)

! ZR9    : (NPROMA,NFLEVG)       ; R
! ZCP9   : (NPROMA,NFLEVG)       ; CP

      REAL ZR9(NPROMA,NFLEVG),ZCP9(NPROMA,NFLEVG)

! ZR95   : (NPROMA,NFLEVG)       ; R  (TRAJECTORY)
! ZCP95  : (NPROMA,NFLEVG)       ; CP (TRAJECTORY)

      REAL ZR95(NPROMA,NFLEVG),ZCP95(NPROMA,NFLEVG)

! ZPHI9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF9 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

      REAL ZPHI9(NPROMA,0:NFLEVG),ZPHIF9(NPROMA,NFLEVG)

! ZPHI95  : (NPROMA,0:NFLEVG)    ; HALF LEVEL GEOPOTENTIAL (TRAJECTORY)
! ZPHIF95 : (NPROMA,  NFLEVG)    ; FULL LEVEL GEOPOTENTIAL (TRAJECTORY)

      REAL ZPHI95(NPROMA,0:NFLEVG),ZPHIF95(NPROMA,NFLEVG)

! ZMU0  : (NPROMA)            ; SOLAR ANGLE
! ZMU0M : (NPROMA)            ; SOLAR ANGLE (between radiation steps)

      REAL ZMU0(NPROMA)
      REAL ZMU0M(NPROMA)

!     --- ECMWF EXTRA ARRAYS, TIME 1 ---

      REAL ZPRS1 (NPROMA,0:NFLEVG), ZPRSF1  (NPROMA,NFLEVG)
      REAL ZPRS15(NPROMA,0:NFLEVG), ZPRSF15 (NPROMA,NFLEVG)

!     --- TRAJECTORY VARIABLES FOR CALLPARAD ---

      REAL ZTT95   (NPROMA,NFLEVG)
      REAL ZQT95   (NPROMA,NFLEVG)
      REAL ZUT95   (NPROMA,NFLEVG)
      REAL ZVT95   (NPROMA,NFLEVG)
      REAL ZTENT5  (NPROMA,NFLEVG)
      REAL ZTENQ5  (NPROMA,NFLEVG)
      REAL ZTENU5  (NPROMA,NFLEVG)
      REAL ZTENV5  (NPROMA,NFLEVG)
      REAL ZVVEL5  (NPROMA,NFLEVG)
      REAL ZSPT95  (NPROMA)
      REAL ZSPT15  (NPROMA)
      REAL ZEMTED5 (NPROMA,NFLEVG+1)
      REAL ZTRSOL5 (NPROMA,NFLEVG+1)
      REAL ZWSA95  (NPROMA,NCSS)
      REAL ZTSA95  (NPROMA,NCSS)
      REAL ZSNS95  (NPROMA)
      REAL ZWL95   (NPROMA)
      REAL ZTL95   (NPROMA)
      REAL ZUSTR95 (NPROMA)
      REAL ZVSTR95 (NPROMA)
      REAL ZAHFS95 (NPROMA)
      REAL ZEVAP95 (NPROMA)
      REAL ZASQ95  (NPROMA) 
      REAL ZNTOP5  (NPROMA) 
      REAL ZNBAS5  (NPROMA) 
      REAL ZACPR5  (NPROMA) 
      REAL ZGZ0M5  (NPROMA)
      REAL ZLZ0H5  (NPROMA)

!     --- FLUXES FROM PARAMETERISATIONS ---
      REAL ZDIFTQ(NPROMA,0:NFLEVG), ZDIFTS(NPROMA,0:NFLEVG)
      REAL ZSTRTU(NPROMA,0:NFLEVG), ZSTRTV(NPROMA,0:NFLEVG)

!     --- SURFACE TENDENCIES ---
      REAL ZTLE1(NPROMA)

      INTEGER IBUFP1(NDGSA:NDGEN)
      REAL ZGP (NPROMA,NGP)
      REAL ZGP1(NPROMA,NGPP)
      REAL ZGP5(NPROMA,NGP5)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "mgetbuf.h"
      END INTERFACE

!     ------------------------------------------------------------------


!*       1.    Interface to global arrays.
!              ---------------------------


!*       1.1   INITIAL COMPUTATIONS

      CALL TSKVAL(ITASK,IGPTSK)
      IPCT  = NLATPBF(KGL1)
      IF (LMESSP) THEN
        IST   = 1
        IEND  = KNUMB
        ISTC  = 1
        IENDC = KNUMB
      ELSE
        IST   = NDIST(KGL1)
        IEND  = NDIEND(KGL2)
        ISTC  = NDIST(KGL1)
        IENDC = NDIEND(KGL2)
      ENDIF        
! Adiabatic NNMI iteration
      LLADNMI = CDCONF.EQ.'E' .OR. CDCONF.EQ.'F'
! Physics is called in CPGLAG
      LLDIAB  = LEPHYS .AND. LAGPHY

!*       1.2   SEMI-LAGRANGIAN BUFFERS

      IF (LMESSP) THEN
        IB2=(KSTGLO-1)/NPROMA+1
      ELSE
        IUSE=NSLBCT(6,IPCT)
        IB2=MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,
     &              LMLTSK,LLNEWB)
        IF(LLNEWB) THEN
          PB2(:,:,IB2)=0.
        ENDIF
      ENDIF
      IF(LSLAG) THEN
        CALL ABOR1('CPGLAGAD : ADJOINT semi-lag. not coded')
      ENDIF

!*       1.4   BUFFER POINTER

      IF(LSLAG.AND..NOT.LMESSP) THEN
        IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSA,NDGUN))
        IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGEN,NDGUX))
        DO JGL = IGLST,IGLEN
          IPCTY=NLATPBF(JGL)
          IUSEY=NSLBCT(5,IPCTY)
          IBUFP1(JGL)=MGETBUF(IPCTY,IUSEY,NBFPSL1,NSLB1,
     &     NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
        ENDDO
      ENDIF

      IF (.NOT.LLADNMI.AND.LLDIAB.AND.LETRAJP) THEN 

!     ------------------------------------------------------------------

!*       2.   PREPARE FOR PHYSICS  COMPUTATIONS  (part I) (TRAJECTORY)
!             -------------------------------------------


!*       2.1   READ TRAJECTORY AT T-DT

        IFIELDS=NG3D95*NFLEVG+NG3P95*(NFLEVG+1)+NG3S95*NCSS+NG2D95   
        CALL RDPHTRAJ (NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS
     &                ,ZTT95  ,ZQT95
     &                ,ZUT95  ,ZVT95  ,ZVVEL5
     &                ,ZSPT95 ,ZSPT15
     &                ,ZTENT5 ,ZTENQ5      
     &                ,ZTENU5 ,ZTENV5 
     &                ,ZEMTED5,ZTRSOL5,ZWSA95 ,ZTSA95
     &                ,ZSNS95 ,ZWL95  ,ZTL95  ,ZUSTR95
     &                ,ZVSTR95,ZAHFS95,ZEVAP95,ZASQ95 
     &                ,ZNTOP5 ,ZNBAS5 ,ZACPR5           
     &                ,ZGZ0M5 ,ZLZ0H5                     )

!*       2.2   SURFACE PRESSURE VARIABLES  (TRAJECTORY)

        DO JROF=IST,IEND
          IF(NLOSP.EQ.0)THEN
            ZPRE95(JROF,NFLEVG)=EXP(ZSPT95(JROF))
          ELSEIF(NLOSP.EQ.1)THEN
            ZPRE95(JROF,NFLEVG)=ZSPT95(JROF)
          ENDIF
        ENDDO

!*       2.3   SURFACE FIELDS FOR PHYSICS  (TRAJECTORY)

        CALL SC2RDG(NPROMA,IPCT,NGP5,NIOGP5,NDGSA,
     &   GP5BUF,NLENGP5B,NSTAGP5B(IPCT),KSTGLO,LIOGP5,
     &   ISTC,IENDC,NPCKFGP5,NEXPBGP5,ZGP5)

!     ------------------------------------------------------------------

!*       3.   PREPARE FOR PHYSICS  COMPUTATIONS  (part II)  (TRAJECTORY)
!             --------------------------------------------

!*      3.1   Compute pressure

        CALL GPPREH  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE95)

!*      3.2   Compute auxiliary arrays related to the vertical

        CALL GPXYB  (NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &       ,ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZALPH95,ZDUM
     &       ,ZRPRE95,ZRPP95)
        CALL GPPREF  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9
     &               ,ZPRE95,ZPREF95)

!*      3.3   Compute R, Cp (and Kappa=ZDUM)

        CALL GPRCP  (NPROMA,IST,IEND,NFLEVG,ZQT95
     &       ,ZDUM,ZDUM,ZCP95,ZR95,ZDUM)

!*       3.4   Integrate Hydrostatics

        DO JROF=IST,IEND
          ZPHI95(JROF,NFLEVG) = POROG(JROF)
        ENDDO

        CALL GPGEO  (NPROMA,IST,IEND,NFLEVG
     &     ,ZPHI95,ZPHIF95,ZTT95,ZR95,ZLNPR95,ZALPH95)

!*       3.5   Astronomy.

        DO JROF=IST,IEND
          ZMU0(JROF)=MAX( RSIDEC*PGEMU(JROF)
     &     -RCODEC*RCOVSR*SQRT(1.-PGEMU(JROF)**2)*COS(PGELAM(JROF))
     &     +RCODEC*RSIVSR*SQRT(1.-PGEMU(JROF)**2)*SIN(PGELAM(JROF))
     &     ,0.)
        ENDDO

        DO JROF=IST,IEND
          ZMU0M(JROF)=MAX( RSIDECM*PGEMU(JROF)
     &     -RCODECM*RCOVSRM*SQRT(1.-PGEMU(JROF)**2)*COS(PGELAM(JROF))
     &     +RCODECM*RSIVSRM*SQRT(1.-PGEMU(JROF)**2)*SIN(PGELAM(JROF))
     &     ,0.)
        ENDDO

!       3.6   Provisional pressure at t+dt   

        IF (NLOSP.EQ.0) THEN
          DO JROF=IST,IEND
            ZPRS15(JROF,NFLEVG) = EXP(ZSPT15(JROF))
          ENDDO
        ELSE
          DO JROF=IST,IEND
            ZPRS15(JROF,NFLEVG) = ZSPT15(JROF)
          ENDDO
        ENDIF

        CALL GPPRE  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRS15,ZPRSF15)


!*       3.9 MISC.

!     SOLAR FLUX AT THE TOP (/YOMPHY3/)
!      introduce season correction
        RII0 = RIP0

        ZDTPHY=TDT
        TSPHY = MAX(ZDTPHY,1.)


!*      3.7 Initialisation of local arrays


        ZPRE9F (:,:) = 0.
        ZRDELP9(:,:) = 0.
        ZLNPR9 (:,:) = 0.
        ZALPH9 (:,:) = 0.
        ZRTGR9 (:,:) = 0.
        ZRPRE9 (:,:) = 0.
        ZRPP9  (:,:) = 0.
        ZR9    (:,:) = 0.
        ZCP9   (:,:) = 0.
        ZPHIF9 (:,:) = 0.
        ZPRSF1 (:,:) = 0.
        ZDUM   (:,:) = 0.
        ZPRE9  (:,:) = 0.
        ZDELP9 (:,:) = 0.
        ZPHI9  (:,:) = 0.
        ZPRS1  (:,:) = 0.
        ZGP    (:,:) = 0.
        ZGP1   (:,:) = 0.
        ZTLE1  (:)   = 0.
        ZDIFTQ (:,:) = 0.
        ZDIFTS (:,:) = 0.
        ZSTRTU (:,:) = 0.
        ZSTRTV (:,:) = 0.


!     ------------------------------------------------------------------

!*       5.7   SURFACE FIELDS TIMESTEPPING

!          CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
!     S     GPPBUF,NLENGPPB,NSTAGPPB(IPCT),KSTGLO,LIOGPP,
!     S     ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)

        CALL GPTFPAD(IST,IEND,ZGP(1,MGP9),ZGP(1,MGP0),ZGP1)

!------------------------------------------------------------------------          
      ENDIF          
!------------------------------------------------------------------------      

!*       5.5  DIVIDE BY MAP FACTOR

      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          PUT1(JROF,JLEV) = PUT1(JROF,JLEV)/PGM(JROF)
          PVT1(JROF,JLEV) = PVT1(JROF,JLEV)/PGM(JROF)
        ENDDO
      ENDDO

!*       5.4  SEMI-LAGRANGIAN

      IF (LSLAG) THEN
        CALL ABOR1 ('CPGLAG2AD : ADJOINT semi-lag. not coded')
      ENDIF           

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS

      DO JLEV=1,NFLEVG
        ILEV = JLEV-1
        DO JROF=IST,IEND
          PB2(JROF,MSLB2U1+ILEV,IB2)=PB2(JROF,MSLB2U1+ILEV,IB2)+
     &    PUT1(JROF,JLEV)
          PB2(JROF,MSLB2V1+ILEV,IB2)=PB2(JROF,MSLB2V1+ILEV,IB2)+
     &    PVT1(JROF,JLEV)
          PB2(JROF,MSLB2T1+ILEV,IB2)=PB2(JROF,MSLB2T1+ILEV,IB2)+
     &    PTT1(JROF,JLEV)
          PB2(JROF,MSLB2Q1+ILEV,IB2)=PB2(JROF,MSLB2Q1+ILEV,IB2)+
     &    PQT1(JROF,JLEV)
          IF (LSPO3) THEN
            PB2(JROF,MSLB2O31+ILEV,IB2)=PB2(JROF,MSLB2O31+ILEV,IB2)+
     &      PO3T1(JROF,JLEV)
          ENDIF
          PB2(JROF,MSLB2USI+ILEV,IB2)=PB2(JROF,MSLB2USI+ILEV,IB2)+
     &    PUT1(JROF,JLEV)
          PB2(JROF,MSLB2VSI+ILEV,IB2)=PB2(JROF,MSLB2VSI+ILEV,IB2)+
     &    PVT1(JROF,JLEV)
          PB2(JROF,MSLB2TSI+ILEV,IB2)=PB2(JROF,MSLB2TSI+ILEV,IB2)+
     &    PTT1(JROF,JLEV)
        ENDDO
      ENDDO  
      DO JROF=IST,IEND
        PB2(JROF,MSLB2SP1,IB2) =PB2(JROF,MSLB2SP1,IB2)+PSPT1(JROF)
        PB2(JROF,MSLB2SPSI,IB2)=PB2(JROF,MSLB2SPSI,IB2)+PSPT1(JROF)
      ENDDO
      DO JVAR=1,NFPASS
        DO JLEV=1,NFLEVG
          ILEV = NFLEVG*(JVAR-1)+JLEV-1
          DO JROF=IST,IEND
            PB2(JROF,MSLB2SV1+ILEV,IB2)=PB2(JROF,MSLB2SV1+ILEV,IB2)+
     &        PSVT1(JROF,JLEV,JVAR)
          ENDDO
        ENDDO
      ENDDO  

      IF (.NOT.LLADNMI.AND.LLDIAB.AND.LETRAJP) THEN             
!     ------------------------------------------------------------------

!*       4.   CALL E.C.M.W.F. LINEAR PHYSICS
!             ------------------------------

!*       4.5  COMPUTE DIAGNOSTIC QUANTITIES

        DO JROF=IST,IEND
          ZDIFTQ(JROF,NFLEVG)=ZDIFTQ(JROF,NFLEVG) + ZGP(JROF,MVDIE)
          ZGP(JROF,MVDIE) = 0.
          ZDIFTS(JROF,NFLEVG)=ZDIFTS(JROF,NFLEVG) + ZGP(JROF,MVDISSHF) 
          ZGP(JROF,MVDISSHF) = 0.
          ZSTRTU(JROF,NFLEVG)=ZSTRTU(JROF,NFLEVG) + ZGP(JROF,MVDIEWSS)
          ZGP(JROF,MVDIEWSS) = 0.
          ZSTRTV(JROF,NFLEVG)=ZSTRTV(JROF,NFLEVG) + ZGP(JROF,MVDINSSS)
          ZGP(JROF,MVDINSSS) = 0.
        ENDDO

!*       4.4  COMPUTE NEW T+DT FOR SURFACE FIELDS

        DO JROF=IST,IEND    
          ZTLE1(JROF) = ZTLE1(JROF) + ZDTPHY*ZGP1(JROF,MTRENU1)
        ENDDO

!*       4.2  UPDATE TEMPERATURE, HUMIDITY, WIND

        DO JLEV=1,NFLEVG
          ILEV=JLEV-1
          DO JROF=IST,IEND
            PB2(JROF,MSLB2U9+ILEV,IB2)=PB2(JROF,MSLB2U9+ILEV,IB2)+
     &       PB2(JROF,MSLB2U1+ILEV,IB2)
            PB2(JROF,MSLB2U1+ILEV,IB2)=ZDTPHY*PB2(JROF,MSLB2U1+ILEV,IB2)
            PB2(JROF,MSLB2V9+ILEV,IB2)=PB2(JROF,MSLB2V9+ILEV,IB2)+
     &       PB2(JROF,MSLB2V1+ILEV,IB2)
            PB2(JROF,MSLB2V1+ILEV,IB2)=ZDTPHY*PB2(JROF,MSLB2V1+ILEV,IB2)
            PB2(JROF,MSLB2T9+ILEV,IB2)=PB2(JROF,MSLB2T9+ILEV,IB2)+
     &       PB2(JROF,MSLB2T1+ILEV,IB2)
            PB2(JROF,MSLB2T1+ILEV,IB2)=ZDTPHY*PB2(JROF,MSLB2T1+ILEV,IB2)
            PB2(JROF,MSLB2Q9+ILEV,IB2)=PB2(JROF,MSLB2Q9+ILEV,IB2)+
     &       PB2(JROF,MSLB2Q1+ILEV,IB2)
            PB2(JROF,MSLB2Q1+ILEV,IB2)=ZDTPHY*PB2(JROF,MSLB2Q1+ILEV,IB2)
            IF (LSPO3) THEN
              PB2(JROF,MSLB2O39+ILEV,IB2)=PB2(JROF,MSLB2O39+ILEV,IB2)+
     &         PB2(JROF,MSLB2O31+ILEV,IB2)
              PB2(JROF,MSLB2O31+ILEV,IB2)=ZDTPHY*
     &         PB2(JROF,MSLB2O31+ILEV,IB2)
            ENDIF
          ENDDO
        ENDDO

!*     4.1  CALL PHYSICS

!*      Set the linear physics to TRUE

        LLPHYL=LPHYLIN
        LPHYLIN=.TRUE.

        CALL CALLPARAD (IST,IEND,NPROMA,NCSS,NCXP,NVXP,NVXP2
     &  ,NCEXTR,NVEXTR,NVXTR2,NVRADF
     &  ,1,NFLEVG,NSTART,NSTEP
! - INPUT (TRAJECTORY)
     &  ,ZTT95    ,ZQT95 
     &  ,ZUT95    ,ZVT95   ,ZVVEL5
     &  ,ZPRS15   ,ZPRSF15
     &  ,ZPRE95   ,ZPREF95 ,ZDELP95 (1,1)
     &  ,ZPHI95   ,ZPHIF95
     &  ,ZEMTED5  ,ZTRSOL5 ,ZMU0    ,ZMU0M
     &  ,ZSNS95   ,ZTSA95  ,ZWL95   ,ZTL95
     &  ,ZWSA95
     &  ,ZUSTR95  ,ZVSTR95 ,ZAHFS95 ,ZEVAP95
     &  ,ZGP5(1,MVFGETRL5),ZGP5(1,MVFVRLAN5)
     &  ,ZGP5(1,MVFVRLDI5),ZGP5(1,MVFSIG5)
     &  ,ZGP5(1,MVFITM5), ZGP5(1,MVFALBF5) , ZGP5(1,MVFEMISF5)  
     &  ,PGECLO   ,PGESLO ,PRCORI 
     &  ,ZGP5(1,MVFVEG5), ZGP5(1,MVFZ0F5)   
     &  ,ZASQ95   ,ZGP5(1,MVFLZ0H5) , PGEMU  
     &  ,ZGZ0M5   ,ZLZ0H5
! - UPDATED (TRAJECTORY)
     &  ,ZTENT5   ,ZTENQ5  
     &  ,ZTENU5   ,ZTENV5  
     &  ,ZNTOP5   ,ZNBAS5  , ZACPR5
! - INPUT
     &  ,PB2(1,MSLB2T9,IB2), PB2(1,MSLB2Q9,IB2) 
     &  ,PB2(1,MSLB2U9,IB2), PB2(1,MSLB2V9,IB2), PB2(1,MSLB2VVEL,IB2)  
     &  ,ZPRS1    ,ZPRSF1
     &  ,ZPRE9    ,ZPRE9F  , ZDELP9 (1,1)
     &  ,ZPHI9    ,ZPHIF9
     &  ,ZGP(1,MFSNNU9),ZGP(1,MTSLNU9),ZGP(1,MWRENU9),ZGP(1,MTRENU9)
     &  ,ZGP(1,MQLINU9)
     &  ,ZGP(1,MVDIEWSS),ZGP(1,MVDINSSS),ZGP(1,MVDISSHF),ZGP(1,MVDIE)
     &  ,ZGP(1,MVFASQ ) 
! - UPDATED
     &  ,PB2(1,MSLB2T1,IB2) ,PB2(1,MSLB2Q1,IB2) 
     &  ,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) 
     &  ,ZGP(1,MVNACPR)
! - OUTPUT
     &  ,ZDIFTQ ,ZDIFTS,ZSTRTU  ,ZSTRTV
     &  ,ZGP(1,MVDZ0F)  ,ZGP(1,MVDLZ0H)  
     &  ,ZTLE1                                                      )

!*   Set the logical LPHYLIN back to its previous value

        LPHYLIN=LLPHYL     

        CALL GPPREAD (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRS1 ,ZPRSF1 
     &                                            ,ZPRS15,ZPRSF15)

        IF (NLOSP.EQ.0) THEN
          DO JROF=IST,IEND
            PB2(JROF,MSLB2SP1,IB2) = PB2(JROF,MSLB2SP1,IB2)+
     &       ZPRS1 (JROF,NFLEVG)*EXP(ZSPT15(JROF))
            ZPRS1 (JROF,NFLEVG) = 0.
          ENDDO
        ELSE
          DO JROF=IST,IEND
            PB2(JROF,MSLB2SP1,IB2)=PB2(JROF,MSLB2SP1,IB2)+
     &      ZPRS1 (JROF,NFLEVG)      
            ZPRS1 (JROF,NFLEVG) = 0.
          ENDDO
        ENDIF

!*       3.7  ADIABATIC TENDENCIES AS INPUT FOR PHYSICS
!             (SLB2T1 ETC. TEMPORALY USED FOR TENDENCIES)

        CALL GPMKTENDAD(IST,IEND,TSPHY
     &  ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2), PB2(1,MSLB2T1,IB2)
     &  ,PB2(1,MSLB2Q1,IB2),PB2(1,MSLB2O31,IB2),PB2(1,MSLB2L1,IB2)
     &  ,PB2(1,MSLB2I1,IB2),PB2(1,MSLB2A1,IB2)
     &  ,PB2(1,MSLB2U9,IB2),PB2(1,MSLB2V9,IB2), PB2(1,MSLB2T9,IB2)
     &  ,PB2(1,MSLB2Q9,IB2),PB2(1,MSLB2O39,IB2),PB2(1,MSLB2L9,IB2)
     &  ,PB2(1,MSLB2I9,IB2),PB2(1,MSLB2A9,IB2)
     &   )

!*       3.4   Integrate Hydrostatics

        CALL GPGEOAD(NPROMA,IST,IEND,NFLEVG
     &     ,ZPHI9,ZPHIF9,PB2(1,MSLB2T9,IB2),ZR9,ZLNPR9,ZALPH9
     &     ,ZTT95,ZR95,ZLNPR95,ZALPH95)

        DO JROF=IST,IEND
          ZPHI9 (JROF,NFLEVG)=0.
        ENDDO

!*      3.3   Compute R, Cp and Kappa

        CALL GPRCPAD(NPROMA,IST,IEND,NFLEVG,PB2(1,MSLB2Q9,IB2)
     &       ,ZDUM,ZDUM,ZCP9,ZR9,ZDUM,ZCP95,ZR95)

!*      3.2   Compute auxiliary arrays related to the vertical

        CALL GPPREFAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9,ZPRE9
     &   ,ZPRE9F,ZALPH5,ZPRE95,ZPREF95)
        CALL GPXYBAD(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &   ,ZPRE9,ZDELP9(1,1),ZRDELP9,ZLNPR9,ZALPH9,ZRTGR9
     &   ,ZRPRE9,ZRPP9
     &   ,ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZRPRE95,ZRPP95)

!*      3.1   Compute pressure

        CALL GPPREHAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE9 )

!*       2.3   SURFACE FIELDS FOR PHYSICS 

        CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &   GPPBUF,NLENGPPB,NSTAGPPB(IPCT),KSTGLO,LIOGPP,
     &   ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)

!*       2.2   SURFACE PRESSURE VARIABLES

        DO JROF=IST,IEND
          IF(NLOSP.EQ.0)THEN
            PB2(JROF,MSLB2SP9,IB2)=PB2(JROF,MSLB2SP9,IB2)+
     &       ZPRE9 (JROF,NFLEVG)*EXP(ZSPT95(JROF))
            ZPRE9 (JROF,NFLEVG)=0.
          ELSEIF(NLOSP.EQ.1)THEN
            PB2(JROF,MSLB2SP9,IB2)=PB2(JROF,MSLB2SP9,IB2)+
     &       ZPRE9 (JROF,NFLEVG)
            ZPRE9 (JROF,NFLEVG)=0.
          ENDIF
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE CPGLAGAD
