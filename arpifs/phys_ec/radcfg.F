!OPTIONS XOPT(HSFUN)
      SUBROUTINE RADCFG(KST,KEND,KGL1,KGL2,KPROC
     &                 ,KSTGLO ,KPCT, KFLDS, KBLOCKS
     &                 ,LDLAND
     &                 ,PGP    ,PB2
     &                 ,PALBD  ,PALBP  ,PPRE9  ,PPRE9F ,PNEB
     &                 ,PCCC   ,PHCC   ,PLCC   ,PMCC  ,PTCC
     &                 ,PGELAM
     &                 ,PDELP9 ,PEMIR  ,PEMIW  ,PEMIT
     &                 ,PGEMU  ,PMU0M  ,PQSAT
     &                 ,PQICE  ,PQLI   ,PQRAIN ,PRAINT
     &                 )


      USE YOMDIM   , ONLY : NDGSA    ,NFLEV    ,NFLEVG   ,NPROMA
      USE YOMCT0   , ONLY : NSTART   ,LIOGPP   ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : NLOSP    ,TDT
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMRIP   , ONLY : RIP0     ,RCODEC   ,RSIDEC   ,RCOVSR   ,
     &            RSIVSR
      USE YOERIP   , ONLY : RCODECM  ,RSIDECM  ,RCOVSRM  ,RSIVSRM
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,
     &            NBFPSL2  ,NSLB2
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOERAD   , ONLY : NTSW
      USE YOMPHY2  , ONLY : TSPHY
      USE YOMPHY3  , ONLY : RII0
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NCSS     ,NVRADF
      USE YOMOZODM , ONLY : TOZ2DDM  ,TOZ3DBDM
      USE PTRSLB2  , ONLY : MSLB2T9  ,MSLB2Q9  ,MSLB2L9  ,MSLB2I9  ,
     &            MSLB2A9  ,MSLB2SP9 ,MSLB2VVEL
      USE PTRGP0   , ONLY : MGP0
      USE PTRGP9   , ONLY : MGP9     ,MTSLNU9  ,MQLINU9  ,MFSNNU9  ,
     &            MTRENU9  ,MWRENU9
      USE PTRGPD   , ONLY : MVFALBF  ,MVFEMISF ,MVFITM   ,MVFVEG   ,
     &            MVNTOP   ,MVNBAS   ,MVNACPR  ,MVRCLFR  ,MVRCLLW  ,
     &            MVRCLIW

#ifdef DOC
!**** *RADCFG* - Radiation calculations on fine grid

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *RADCFG*

!        Explicit arguments :
!        --------------------
!        KST,KEND  : FIRST AND LAST GRID POINTS FOR COMPUTATIONS
!        KPROC     : AID TO DEBUG
!        PGP       : GRID POINT ARRAYS
!        PB2       : semilagrangian buffer 2

!        LDLAND    : LAND MASK (.T. OVER LAND)

!        PALBD     : DIFFUSE ALBEDO IN THE NSW SW INTERVALS
!        PALBP     : PARALLEL ALBEDO IN THE NSW SW INTERVALS
!        PPRE9     : HALF LEVEL PRESSURE
!        PPRE9F    : FULL LEVEL PRESSURE
!        PNEB      : FRACTIONAL CLOUDINESS FOR RADIATION
!        PCCC      : CONVECTIVE CLOUD COVER DIAGNOSTIC
!        PHCC      : HIGH CLOUD COVER DIAGNOSTIC
!        PLCC      : LOW CLOUD COVER DIAGNOSTIC
!        PMCC      : MEDIUM CLOUD COVER DIAGNOSTIC
!        PTCC      : TOTAL CLOUD COVER DIAGNOSTIC
!        PDELP9    : PRESSURE DIFFERENCE ACROSS LAYERS
!        PEMIR     : MODEL SURFACE LONGWAVE OUTSIDE WINDOW EMISSIVITY
!        PEMIW     : MODEL SURFACE LONGWAVE WINDOW EMISSIVITY
!        PEMIT     : MODEL SURFACE LONGWAVE EMISSIVITY
!        PGEMU     : SINE OF LATITUDE ON THE REAL EARTH
!        PMU0M     : SOLAR ANGLE (BETWEEN RADIATION STEPS)
!        PQSAT     : SPECIFIC HUMIDITY AT SATURATION
!        PQICE     : SPECIFIC HUMIDITY OF SOLID WATER FOR RADIATION
!        PQLI      : SPECIFIC HUMIDITY OF LIQUID WATER FOR RADIATION
!        PQRAIN    : SPECIFIC HUMIDITY OF RAIN WATER FOR RADIATION
!        PRAINT    : RAIN RATE FOR RADIATION

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by RADDRV.

!     Reference.
!     ----------

!     Author.
!     -------
!        George Mozdzynski  *ECMWF*

!     Modifications.
!     --------------
!      Original : 94-12-5
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PB2  (NPROMA,KFLDS,KBLOCKS)

!     POINTER BLOCKS

!     boundaries

      REAL PGEMU  (NPROMA )
      REAL PGELAM (NPROMA )

! PPRE9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! PPRE9F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE
      REAL PPRE9(NPROMA,0:NFLEVG),PPRE9F(NPROMA,NFLEVG)
! PDELP9 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP9: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR9 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH9 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS

      REAL PDELP9(NPROMA,0:NFLEVG+1)
      REAL ZRDELP9(NPROMA,NFLEVG)
      REAL ZLNPR9 (NPROMA,NFLEVG)
      REAL ZALPH9 (NPROMA,NFLEVG)
      REAL ZDUM   (NPROMA,NFLEVG)

! ZR9    : (NPROMA,NFLEVG)       ; R
! ZCP9   : (NPROMA,NFLEVG)       ; CP

      REAL ZR9(NPROMA,NFLEVG),ZCP9(NPROMA,NFLEVG)


! ZMU0  : (NPROMA)            ; SOLAR ANGLE
! PMU0M : (NPROMA)            ; SOLAR ANGLE (between radiation steps)

      REAL ZMU0(NPROMA)
      REAL PMU0M(NPROMA)

      LOGICAL LDLAND(NPROMA)

! - 1D (GEOGRAPHICAL DISTRIBUTION) .

! PALBD      : DIFFUSE ALBEDO IN THE NSW SW INTERVALS
! PALBP      : PARALLEL ALBEDO IN THE NSW SW INTERVALS

      REAL PALBD(NPROMA,NTSW)
      REAL PALBP(NPROMA,NTSW)

! - 2D (1:KLEV) .

! PNEB       : FRACTIONAL CLOUDINESS FOR RADIATION.
! PQICE      : SPECIFIC HUMIDITY OF SOLID WATER FOR RADIATION.
! PQLI       : SPECIFIC HUMIDITY OF LIQUID WATER FOR RADIATION.
! PQRAIN     : SPECIFIC HUMIDITY OF RAIN WATER FOR RADIATION.
! PRAINT     : RAIN RATE FOR RADIATION.
! PQSAT      : SPECIFIC HUMIDITY AT SATURATION.

      REAL PNEB (NPROMA,NFLEVG),PQLI (NPROMA,NFLEVG)
     &  ,  PQSAT(NPROMA,NFLEVG),PQICE(NPROMA,NFLEVG)
     &  ,  PQRAIN(NPROMA,NFLEVG),PRAINT(NPROMA,NFLEVG)

! - 1D (DIAGNOSTIC) .

! PEMIR      : MODEL SURFACE LONGWAVE OUTSIDE WINDOW EMISSIVITY.
! PEMIW      : MODEL SURFACE LONGWAVE WINDOW EMISSIVITY.
! PEMIT      : MODEL SURFACE LONGWAVE EMISSIVITY.
! PCCC       : CONVECTIVE CLOUD COVER
! PLCC       : LOW CLOUD COVER
! PMCC       : MEDIUM CLOUD COVER
! PHCC       : HIGH CLOUD COVER
! PTCC       : TOTAL CLOUD COVER

      REAL PEMIR(NPROMA),PEMIW(NPROMA), PEMIT(NPROMA)
      REAL PTCC(NPROMA), PCCC(NPROMA), PLCC(NPROMA), 
     &     PMCC(NPROMA), PHCC(NPROMA)
      REAL PGP (NPROMA,NGP)

      INTERFACE
#include "sc2rdg.h"
#include "mfindbuf.h"
      END INTERFACE


!     ------------------------------------------------------------------


!*       1.    Interface to global arrays.
!              ---------------------------


!*       1.1   INITIAL COMPUTATIONS

!      print *,' Enter RADCFG ' 
      
      IPCT=KPCT
      IF(NSTEP.GT.0) THEN
        LLFSTEP=.FALSE.
      ELSE
        LLFSTEP=.TRUE.
      ENDIF

      IF( LMESSP )THEN
        IST =KST
        IEND=KEND
        ISTC =KST
        IENDC=KEND
      ELSE
        IST =NDIST(KGL1)
        IEND=NDIEND(KGL2)
        ISTC=NCIST(KGL1)
        IENDC=NCIEND(KGL2)
      ENDIF

!*       1.5   SURFACE PRESSURE VARIABLES

      IB2=MFINDBUF(IPCT,NBFPSL2,NSLB2)

      DO JROF=IST,IEND
        IF(NLOSP.EQ.0)THEN
          PPRE9 (JROF,NFLEVG)=EXP(PB2(JROF,MSLB2SP9,IB2))
        ELSEIF(NLOSP.EQ.1)THEN
          PPRE9 (JROF,NFLEVG)=PB2(JROF,MSLB2SP9,IB2)
        ENDIF
      ENDDO

!*       1.6   SURFACE FIELDS FOR PHYSICS
      CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &  GPPBUF,NLENGPPB,NSTAGPPB(IPCT),KSTGLO,LIOGPP,
     &  ISTC,IENDC,NPCKFGP,NEXPBGP,PGP)

!--------------------------------- pointer from soil humidity      
!      IQLINU9 =KGPP+MQLINU9
      
!--------------------------------- pointer from rain water and rain rate      
      
      

      IF(LLFSTEP) THEN
        DO JFLD=1,NGPP
          DO JROF=IST,IEND
            PGP(JROF,MGP9-1+JFLD) = PGP(JROF,MGP0-1+JFLD)
          ENDDO
        ENDDO
      ENDIF


!     ------------------------------------------------------------------

!*       3.   PREPARE FOR PHYSICS  COMPUTATIONS
!             ---------------------------------

!*       3.1   Compute pressure
      CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,PPRE9)

!*       3.2   Compute auxiliary arrays related to the vertical
      CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &          ,PPRE9,PDELP9(1,1),ZRDELP9,ZLNPR9,ZALPH9,ZDUM
     &          ,ZDUM,ZDUM)
      CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9,PPRE9,PPRE9F)

!*       3.3   Compute R, Cp (and Kappa=ZDUM)
      CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PB2(1,MSLB2Q9,IB2),
     &   PB2(1,MSLB2I9,IB2),PB2(1,MSLB2L9,IB2),
     &   ZCP9,ZR9,ZDUM)

!*       3.5   Astronomy.
      DO JROF=IST,IEND
        ZMU0(JROF)=MAX( RSIDEC*PGEMU(JROF)
     &   -RCODEC*RCOVSR*SQRT(1.-PGEMU(JROF)**2)*COS(PGELAM(JROF))
     &   +RCODEC*RSIVSR*SQRT(1.-PGEMU(JROF)**2)*SIN(PGELAM(JROF))
     &   ,0.)
      ENDDO

      DO JROF=IST,IEND
        PMU0M(JROF)=MAX( RSIDECM*PGEMU(JROF)
     &   -RCODECM*RCOVSRM*SQRT(1.-PGEMU(JROF)**2)*COS(PGELAM(JROF))
     &   +RCODECM*RSIVSRM*SQRT(1.-PGEMU(JROF)**2)*SIN(PGELAM(JROF))
     &   ,0.)
      ENDDO

!*       3.7  ADIABATIC TENDENCIES AS INPUT FOR PHYSICS
!             (SLB2T1 ETC. TEMPORALY USED FOR TENDENCIES)
      ZDTPHY=TDT
      TSPHY = MAX(ZDTPHY,1.)

!*       3.9 MISC.
!     SOLAR FLUX AT THE TOP (/YOMPHY3/)
!      introduce season correction
      RII0 = RIP0

!     ------------------------------------------------------------------

!*       4.   CALL PHYSICS
!             -------------


!*     4.1  CALL PHYSICS NECESSARY FOR RADINT

!      print *,' RADCFG just before RADPAR '
      CALL RADPAR (IST,IEND,NPROMA,NCSS,NVRADF
     &  ,1,NFLEVG,KPROC,NSTART,NSTEP
! - INPUT
     &  ,PPRE9   ,PPRE9F
     &  ,PB2(1,MSLB2T9,IB2) ,PB2(1,MSLB2Q9,IB2)
     &  ,PB2(1,MSLB2L9,IB2) ,PB2(1,MSLB2I9,IB2) ,PB2(1,MSLB2A9,IB2)
     &  ,PGP(1,MFSNNU9)     ,PGP(1,MTSLNU9)     ,PGP(1,MWRENU9)
     &  ,PGP(1,MTRENU9)     ,PGP(1,MQLINU9)     ,PB2(1,MSLB2VVEL,IB2)
     &  ,PGP(1,MVFALBF)     ,PGP(1,MVFEMISF)
     &  ,PGP(1,MVFITM)      ,PGP(1,MVFVEG)
     &  ,PMU0M
! - UPDATED
     &  ,PGP(1,MVNTOP)      ,PGP(1,MVNBAS)      ,PGP(1,MVNACPR)
! - OUTPUT
     &  ,LDLAND  ,PALBD  ,PALBP
     &  ,PNEB    ,PQICE  ,PQLI   ,PQSAT 
     &  ,PCCC    ,PHCC   ,PLCC   ,PMCC   ,PTCC  
     &  ,PEMIR   ,PEMIW  ,PEMIT
     &  ,PGP(1,MVRCLFR)  ,PGP(1,MVRCLLW) ,PGP(1,MVRCLIW)      )

!      print *,' RADCFG just after RADPAR '

! -- temporary
      DO JK=1,NFLEV
        DO JL=IST,IEND
          PQRAIN(JL,JK)=0.
          PRAINT(JL,JK)=0.
        ENDDO
      ENDDO



!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADCFG
