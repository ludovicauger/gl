      SUBROUTINE FPVERT(CDCONF,KSTART,KPROF,KPCT,KFPCT,KBSR,KSTGLO,
     &                  PTSO,PTSI,PFISI,PFISO,PIN)


      USE YOMDIM   , ONLY : NDGSAL   ,NFLEVG   ,NFPASS   ,LGPQ     ,
     &            LGPL     ,LGPI     ,LGPA     ,LSPQ     ,LSPL     ,
     &            LSPI     ,LSPA     ,NFPDYNB
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMFPC   , ONLY : RFP3H    ,NRFP3S   ,NFP3H    ,NFP3S    ,
     &            LFPNHPD  ,LFPNHVD  ,LFPNHVW  ,
     &            FPBL     ,LFPQ     ,LSNOWI   ,LSNOWO
      USE YOMFPG   , ONLY : FPVALH   ,FPVBH    ,NFPLEV
      USE YOMVPOS  , ONLY : NLEVSCVA ,NLEVUMOM ,NLEVTEMP ,NLEVGEOP ,
     &            NLEVWIND ,NLEVSHUM ,NLEVRHUM ,NLEVLWAT ,NLEVSNOW ,
     &            NLEVCLFR ,NLEVVMOM ,NLEVDIVE ,NLEVPSI  ,NLEVTETA ,
     &            NLEVTHPW ,NLEVVVEL ,NLEVEPTH ,NLEVABSV ,NLEVSTDF ,
     &            NLEVSHDF ,NLEVPOTV ,NLEVWEPV ,NLEVVORT ,NLEVKHI  ,
     &            NLEVPRES ,NLEVUA01 ,NLEVUA02 ,NLEVUA03 ,NLEVUA04 ,
     &            NLEVUA05 ,NLEVUA06 ,NLEVUA07 ,NLEVUA08 ,NLEVUA09 ,
     &            NLEVUA10 ,NLEVUA11 ,NLEVUA12 ,NLEVUA13 ,NLEVUA14 ,
     &            NLEVUA15 ,NLEVUA16 ,LFPMSLP  ,LFPSP    ,LFPORO   ,
     &            LFPGM    ,LFPFOL   ,LFPSU1   ,LFPSU2   ,LFPSU3   ,
     &            LFPSU4   ,LFPSU5   ,NLEVPDEP ,NLEVVDIV ,NLEVWVEL ,
     &            LFPWWS
      USE YOMCST   , ONLY : RG       ,RATM
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMAFPDS , ONLY : NFPALEV  ,NAFPOS   ,MFPUT2   ,MFPVT2   ,
     &            MFPTT2   ,MFPQT2   ,MFPWT2   ,MFPST2   ,MFPSPT2  ,
     &            MFPAPT2  ,MFPUPT2  ,MFPPDE2  ,MFPVDI2  ,MFPWVE2  ,
     &            MFPFI2
      USE YOMFPSC2 , ONLY : NFPROMAL
      USE YOMFPIOS , ONLY : NIOFPA   ,NPCKFFPA ,NEXPBFPA ,LIOFPA
      USE YOMAFPB  , ONLY : NLENAFPBL,AFPBUF   ,NSTAAFPB

#ifdef DOC

!**** *FPVERT*  - FULL-POS INTERFACE TO APACHE (VERTICAL INTERPOLATIONS)

!     PURPOSE.
!     --------
!        Full-POS interface to APACHE, to perform vertical post-processing
!        from model levels to height or eta levels

!**   INTERFACE.
!     ----------
!       *CALL* *FPVERT*

!        EXPLICIT ARGUMENTS
!        --------------------
!               INPUT :
!               ------
!        CDCONF    : configuration of work
!        KSTART    : start of work
!        KPROF     : depth of work
!        KPCT      : model packet pointer
!        KFPCT     : pos-processing packet pointer
!        KBSR      : buffer subrow
!        KSTGLO    : global offset (used in message passing version)
!        PTSO      : output surface temperature
!        PTSI      : interpolated surf. temperature without altitude correction
!        PFISI     : input surface geopotential
!        PFISO     : output surface geopotential
!        PIN       : horizontally interpolated data on model levels 

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL  : 94-04-08
!        Modified  : 95-01-20 Thierry Bergot (spectral filtering for all
!                    fields in PV levels except wind component and Psi/Khi)
!        L. Isaksen: 96-02-20  NFLEV --> NFLEVG
!        K.YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        R. El Khatib : 97-06-02  3 NH fields
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!     ==== CONTROL VARIABLES ===

      LOGICAL LLSCVA(NFPASS)
      INTEGER ISVPP(NFPASS)
      CHARACTER CDCONF*1

!     ==== INPUT FIELDS ===

      REAL    PIN(NFPROMAL,NFPDYNB)


!     ==== WORKING ARRAYS ===

!     ZTSC      : interpolated surf. temperature with altitude correction
!     ZWVELH2   : true vertical velocity post-processed at half-levels of pp.
!                ZWVELH2(.,JLEV,0) : half level above full level JLEV
!                ZWVELH2(.,JLEV,1) : half level below full level JLEV
!     ZPRESH    : half levels of pp. (same rule as above)
      REAL ZUT0(NFPROMAL,0:NFLEVG), ZVT0(NFPROMAL,0:NFLEVG)
      REAL ZTT0(NFPROMAL,0:NFLEVG), ZQT0(NFPROMAL,0:NFLEVG)
      REAL ZWT0(NFPROMAL,0:NFLEVG), ZST0(NFPROMAL,0:NFLEVG)
      REAL ZAT0(NFPROMAL,0:NFLEVG), ZWWT0(NFPROMAL,0:NFLEVG)
      REAL ZSVT0(NFPROMAL,0:NFLEVG,NFPASS)
      REAL ZPDT0(NFPROMAL,0:NFLEVG)
      REAL PFISO(NFPROMAL),PFISI(NFPROMAL),PTSO(NFPROMAL),PTSI(NFPROMAL)
      REAL ZRH(NFPROMAL,NFPALEV), ZTSC(NFPROMAL), ZORG(NFPROMAL,NFPALEV)
      REAL,ALLOCATABLE :: ZWVELH2(:,:,:)
      REAL,ALLOCATABLE :: ZPRESH (:,:,:)


!     ==== OUTPUT BASIC FIELDS ON POST-PROCESSING LEVELS ===

      REAL ZGT2(NFPROMAL,NAFPOS)


!     Interface for using sc2rdg and sc2wrg

      INTERFACE
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    SPLIT INPUT ARRAY 
!              -----------------

      LLDIM=.FALSE.
      LLUVDZ=.FALSE.
      IGPP=99999
      IGPIN=1
      IFPROMA=1
      CALL CPVPOSPR(LLDIM,IGPP,IGPIN,IFPROMA,.FALSE.,.FALSE.,LLUVDZ,
     &              LFPMSLP,LFPORO,LFPGM ,LFPSP ,LFPFOL,
     &              LFPSU1 ,LFPSU2,LFPSU3,LFPSU4,LFPSU5,LFPWWS,
     &              NLEVUMOM,NLEVTEMP,NLEVGEOP,NLEVWIND,NLEVSHUM,
     &              NLEVRHUM,NLEVSCVA,NLEVLWAT,NLEVSNOW,NLEVCLFR,
     &              NLEVDIVE,NLEVPSI ,NLEVTETA,NLEVTHPW,NLEVVVEL,
     &              NLEVEPTH,NLEVABSV,NLEVSTDF,NLEVSHDF,NLEVPOTV,
     &              NLEVWEPV,NLEVVMOM,NLEVVORT,NLEVKHI ,NLEVPRES,
     &              NLEVUA01,NLEVUA02,NLEVUA03,NLEVUA04,NLEVUA05,
     &              NLEVUA06,NLEVUA07,NLEVUA08,NLEVUA09,NLEVUA10,
     &              NLEVUA11,NLEVUA12,NLEVUA13,NLEVUA14,NLEVUA15,
     &              NLEVUA16,NLEVPDEP,NLEVVDIV,NLEVWVEL,
     &              LLUMOM,LLVMOM,LLTEMP,LLLWAT,LLSNOW,LLCLFR,LLGEOP,
     &              LLWIND,LLSHUM,LLRHUM,LLDIVE,LLVORT,LLPSI ,LLKHI ,
     &              LLTETA,LLTHPW,LLVVEL,LLEPTH,LLABSV,LLSTDF,LLSHDF,
     &              LLPOTV,LLWEPV,LLSCVA,LLPRES,LLUA01,LLUA02,LLUA03,
     &              LLUA04,LLUA05,LLUA06,LLUA07,LLUA08,LLUA09,LLUA10,
     &              LLUA11,LLUA12,LLUA13,LLUA14,LLUA15,LLUA16,LLPDEP,
     &              LLVDIV,LLWVEL,
     &              IUPP ,IVBB ,ITPP ,IQPP ,IWPP ,ISPP ,IAPP ,IGEOP,
     &              IWIND,IHRL ,ISVPP,IDIV ,IVORB,IDIVB,IVOR ,IPSI ,
     &              IKHIB,IPSIB,IKHI ,ITETA,ITHPW,IVVEL,IEPTH,IABSV,
     &              IABSB,ISTDF,ISHDF,IPOTV,IWEPV,IMSLP,IORO ,IGM  ,
     &              ISP  ,IFOL ,IUAP ,IUA01,IUA02,IUA03,IUA04,IUA05,
     &              IUA06,IUA07,IUA08,IUA09,IUA10,IUA11,IUA12,IUA13,
     &              IUA14,IUA15,IUA16,IPDEP,IVDIV,IWVEL,
     &              ISU01,ISU02,ISU03,ISU04,ISU05,IWWS ,
     &              IFLDGT1,IFLDPDG,ISPAFP,ISPDFP,ISPBFP,IFLDGT0,IFLDYN,
     &              IAVECFP,IBVECFP,IASCAFP,IBSCAFP,ILEI,ILED,
     &              IAUX3FP,IGT03FP,.FALSE.)

      DO JVAR=NFPASS,1,-1
        IF (LLSCVA(JVAR)) THEN
          ISVPP0=ISVPP(JVAR)
        ENDIF
      ENDDO


!*       2.    SPLIT OUTPUT ARRAY 
!              ------------------

      DO JFLD=1,NAFPOS
        DO JGL=KSTART,KPROF
          ZGT2(JGL,JFLD)=0.
        ENDDO
      ENDDO


!*       4.    TRANSFORM OUTPUT LEVELS INTO PRESSURES
!              --------------------------------------

      IF (CDCONF.EQ.'Z') THEN
        IF (NFP3H.EQ.0) THEN
!           Only surface pressure >> arbitrary upper air pressure
          IOPLEV=1
          ALLOCATE(ZPRESH(NFPROMAL,IOPLEV,0:1))
          DO JI=KSTART,KPROF
            ZGT2(JI,MFPUPT2)=RATM
          ENDDO
        ELSE
          IOPLEV=NFP3H
          ALLOCATE(ZPRESH(NFPROMAL,IOPLEV,0:1))
          CALL FPPS(CDCONF,NFPROMAL,KSTART,KPROF,IOPLEV,
     &     RFP3H,
     &     FPVALH,FPVBH,NFPLEV,NRFP3S,
     &     PFISI,PFISO,
     &     PIN(1,ITPP),PIN(1,IQPP),PIN(1,ISPP),PIN(1,IWPP),
     &     PIN(1,ISP),PTSI,ZGT2(1,MFPUPT2),ZPRESH)
        ENDIF
      ELSEIF (CDCONF.EQ.'E') THEN
        IF (NFP3S.EQ.0) THEN
!           Only surface pressure >> arbitrary upper air pressure
          IOPLEV=1
          ALLOCATE(ZPRESH(NFPROMAL,IOPLEV,0:1))
          DO JI=KSTART,KPROF
            ZGT2(JI,MFPUPT2)=RATM
          ENDDO
        ELSE
          IOPLEV=NFP3S
          ALLOCATE(ZPRESH(NFPROMAL,IOPLEV,0:1))
          CALL FPPS(CDCONF,NFPROMAL,KSTART,KPROF,IOPLEV,
     &     RFP3H,
     &     FPVALH,FPVBH,NFPLEV,NRFP3S,
     &     PFISI,PFISO,
     &     PIN(1,ITPP),PIN(1,IQPP),PIN(1,ISPP),PIN(1,IWPP),
     &     PIN(1,ISP),PTSI,ZGT2(1,MFPUPT2),ZPRESH)
        ENDIF
      ELSE
        CALL ABOR1 (' FPVERT : UNKNOWN CONFIGURATION')
      ENDIF
      LLNIVP=.TRUE.


!*       5.    PERFORM VERTICAL POST-PROCESSING
!              --------------------------------
      IF (MFPFI2.GT.0.AND.CDCONF.EQ.'E') THEN
        LLOBS=.TRUE.
      ELSE
        LLOBS=.FALSE.
      ENDIF
      ZV00=RATM
      ZDTDZSG=RDTDZ1/RG
      DO JL=1,NFLEVG
        DO JGL=KSTART,KPROF
          ZUT0(JGL,JL)=PIN(JGL,IUPP+JL-1)
          ZVT0(JGL,JL)=PIN(JGL,IVBB+JL-1)
          ZTT0(JGL,JL)=PIN(JGL,ITPP+JL-1)
        ENDDO
      ENDDO
      IF (LSPQ.OR.LGPQ) THEN
        DO JL=1,NFLEVG
          DO JGL=KSTART,KPROF
            ZQT0(JGL,JL)=PIN(JGL,IQPP+JL-1)
          ENDDO
        ENDDO
      ENDIF
      IF (LSPL.OR.LGPL) THEN
        DO JL=1,NFLEVG
          DO JGL=KSTART,KPROF
            ZWT0(JGL,JL)=PIN(JGL,IWPP+JL-1)
          ENDDO
        ENDDO
      ENDIF
      IF (LSPI.OR.LGPI) THEN
        DO JL=1,NFLEVG
          DO JGL=KSTART,KPROF
            ZST0(JGL,JL)=PIN(JGL,ISPP+JL-1)
          ENDDO
        ENDDO
      ENDIF
      IF (LSPA.OR.LGPA) THEN
        DO JL=1,NFLEVG
          DO JGL=KSTART,KPROF
            ZAT0(JGL,JL)=PIN(JGL,IAPP+JL-1)
          ENDDO
        ENDDO
      ENDIF
      IF (LLPDEP) THEN
        DO JL=1,NFLEVG
          DO JGL=KSTART,KPROF
            ZPDT0(JGL,JL)=PIN(JGL,IPDEP+JL-1)
          ENDDO
        ENDDO
      ENDIF
      IF (LLWVEL.AND.LFPWWS) THEN
        DO JGL=KSTART,KPROF
          ZWWT0(JGL,NFLEVG)=PIN(JGL,IWWS)
        ENDDO
        DO JL = 1, NFLEVG
          DO JGL=KSTART,KPROF
            ZWWT0(JGL,JL-1)=PIN(JGL,IWVEL+JL-1)
          ENDDO
        ENDDO  
      ENDIF
      DO JGL=KSTART,KPROF
        ZTSC(JGL)=PTSI(JGL)+ZDTDZSG*(PFISO(JGL)-PFISI(JGL))
      ENDDO
      ZMDTDZSG=-ZDTDZSG
      ALLOCATE(ZWVELH2(NFPROMAL,IOPLEV,0:1))
      LLNHVD=LFPNHVD.AND.CDCONF.EQ.'E'
      CALL APACHE(LLNIVP,NFPROMAL,KSTART,KPROF,NFLEVG,IOPLEV,
     &            ZTT0,ZQT0,ZUT0,ZVT0,PIN(1,ISP),PFISI,VAH,VBH,
     &            ZWT0,ZST0,ZAT0,ZPDT0,ZWWT0,LFPNHPD,LLNHVD,LFPNHVW,
     &            ZGT2(1,MFPTT2),ZGT2(1,MFPQT2),ZGT2(1,MFPUT2),
     &            ZGT2(1,MFPVT2),ZGT2(1,MFPSPT2),PFISO,FPVALH,FPVBH,
     &            ZGT2(1,MFPWT2),ZGT2(1,MFPST2),ZGT2(1,MFPAPT2),
     &            ZGT2(1,MFPPDE2),ZWVELH2,ZGT2(1,MFPWVE2),
     &            ZGT2(1,MFPFI2),ZRH,ZORG,LLOBS,ZGT2(1,MFPUPT2),
     &            ZPRESH,PTSI,PTSO,ZTSC,FPBL,ZV00,LFPQ,
     &            LSNOWI,LSNOWO,ZMDTDZSG)
      IF (LLNHVD) THEN
        DO JL=1,IOPLEV
          DO JGL=KSTART,KPROF
            ZGT2(JGL,MFPVDI2+JL-1)=-RG*(ZWVELH2(JGL,JL,1)
     &       -ZWVELH2(JGL,JL,0)) 
          ENDDO
        ENDDO
      ENDIF
      DEALLOCATE(ZWVELH2)
      DEALLOCATE(ZPRESH)

!*       6.    WRITE OUT OUTPUT DATA
!              ---------------------

      ISTAAFPB=NSTAAFPB(KPCT)+NFPROMAL*NAFPOS*(KBSR-1)-1
     &                       +NAFPOS*(KSTGLO-1)
      CALL SC2WRG(NFPROMAL,KFPCT,NAFPOS,NIOFPA,NDGSAL,
     &            AFPBUF,NLENAFPBL,ISTAAFPB,1,LIOFPA,
     &            KSTART,KPROF,NPCKFFPA,NEXPBFPA,ZGT2)

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE FPVERT
