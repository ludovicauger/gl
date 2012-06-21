      SUBROUTINE FPFILLB(KST,KEND,KFPROMA,KFPCT,KSTAFPB,PFP,
     & KDIM,PRFP,KSTAAUX,PFPAUX,PCBUF1,KLEN1,CDCONF,KIOFP,CDNAME)

      USE YOMDIM   , ONLY : NDGSAL   ,NFPPHYB  ,NFPDYNB   
      USE YOMFPIOS , ONLY : NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD , 
     &                      NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,
     &                      NPCKFFPP ,NEXPBFPP ,LIOFPD   ,LIOFPP   
      USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS  ,CNLSM    ,
     &            CNGFIS   ,CNST     ,CNDST    ,CNRDST   ,CNSSW    ,
     &            CNDSW    ,CNCSSW   ,CNCDSW   ,CNSD     ,CNSR     ,
     &            CNAL     ,CNEMIS   ,CNSDOG   ,CNVEG    ,CNACOT   ,
     &            CNDPAT   ,CNSTL1   ,CNSTL2   ,CNSTL3   ,CNSTL4   ,
     &            CNSWL1   ,CNSWL2   ,CNSWL3   ,CNSWL4   ,CNISOR   ,
     &            CNANOR   ,CNSLOR   ,CNLSRH   ,CNSRC    ,CNASQ    ,
     &            CNSKT    ,CNLSP    ,CNCP     ,CNSF     ,CNBLD    ,
     &            CNSSHF   ,CNSLHF   ,CNMSLD   ,CNTCC    ,CN10U    ,
     &            CN10V    ,CN2T     ,CN2D     ,CNSSR    ,CNSTR    ,
     &            CNTSR    ,CNTTR    ,CNEWSS   ,CNNSSS   ,CNE      ,
     &            CNCCC    ,CNLCC    ,CNMCC    ,CNHCC    ,CNLGWS   ,
     &            CNMGWS   ,CNGWD    ,CNMX2T   ,CNMN2T   ,CNRO     ,
     &            CNALB    ,CNIEWSS  ,CNINSSS  ,CNISSHF  ,CNIE     ,
     &            CNCSF    ,CNLSF    ,CNZ0F    ,CNLZ0H   ,CNTCW    ,
     &            CNSSRD   ,CNSTRD   ,CNTCO3   ,CNPSU1   ,CNCHAR   ,
     &            CNPSU3   ,CNPSU4   ,CNPSU5   ,CNPSU6   ,CNPSU7   ,
     &            CNPSU8   ,CNPSU9   ,CNPSU10  ,CNPSU11  ,CNPSU12  ,
     &            CNPSU13  ,CNPSU14  ,CNPSU15  ,CNPSU16  ,CNPSU17  ,
     &            CNPSU18  ,CNPSU19  ,CNPSU20  ,CNPSU21  ,CNPSU22  ,
     &            CNPSU23  ,CNPSU24  ,CNPSU25  ,CNPSU26  ,CNPSU27  ,
     &            CNPSU28  ,CNPSU29  ,CNPSU30  ,CNCLSP   ,CNCCP    ,
     &            CNCLSS   ,CNCCSF   ,CNCUSS   ,CNCVSS   ,CNCSSH   ,
     &            CNCSLH   ,CNCTSP   ,CNCTCC   ,CNCBLD   ,CNCSSR   ,
     &            CNCSTR   ,CNCTSR   ,CNCTTR   ,CNCCCC   ,CNCHCC   ,
     &            CNCMCC   ,CNCLCC   ,CNCUGW   ,CNCVGW   ,CNCE     ,
     &            CNCS     ,CNCLHE   ,CNCLHS   ,CNCC     ,CNCWS    ,
     &            CNCSNS   ,CNCQTO   ,CNCTO3   ,CNCTME   ,CNCICE   ,
     &            CNCLI    ,CNCCVU   ,CNCCVV   ,CNCCVQ   ,CNCCVS   ,
     &            CNCTUQ   ,CNCTUS   ,CNCSOC   ,CNCTHC   ,CNCSOP   ,
     &            CNCTOP   ,CNCSOD   ,CNCTHD   ,CNCFON   ,CNCCHS   ,
     &            CNCEAS   ,CNCSRU   ,CNCDRU   ,CNCIRU   ,CNCETP   ,
     &            CNCTP    ,CNXTCC   ,CNX10U   ,CNX10V   ,CNX2T    ,
     &            CNX2SH   ,CNX2RH   ,CNXCCC   ,CNXHCC   ,CNXMCC   ,
     &            CNXLCC   ,CNXX2T   ,CNXN2T   ,CNXC     ,CNXCVU   ,
     &            CNXCVV   ,CNXCVQ   ,CNXCVS   ,CNXTUU   ,CNXTUV   ,
     &            CNXTUQ   ,CNXTUS   ,CNXGDU   ,CNXGDV   ,CNXLSP   ,
     &            CNXCP    ,CNXLSS   ,CNXCSF   ,CNXSSR   ,CNXSTR   ,
     &            CNXTSR   ,CNXTTR   ,CNXUBL   ,CNXVBL   ,CNXTBL   ,
     &            CNXQBL   ,CNXGBL   ,CNXST    ,CNXDT    ,CNXSW    ,
     &            CNXDW    ,CNXSNS   ,CNBAAL   ,CNBSR    ,CNSNDE   ,
     &            CNALSN   ,CNIC     ,CNZ0H    ,CNHV     ,CNLAI    ,
     &            CND2     ,CNSAB    ,CNARG    ,CNRSMIN  ,CNIVEG   ,
     &            CNFSSW   ,CNFDSW   ,CNAM3DS  ,CNAM2DS  ,CNSP     ,
     &            CNSU1    ,CNSU2    ,CNU      ,CNV      ,CNSTD    ,
     &            CNSHD    ,CNVOR    ,CNDIV    ,CNABS    ,CNDPAT
      USE YOMFPC   , ONLY : NFPCLI   ,
     &            WSXI     ,WDXI     ,RFPCORR  ,RFPCSAB  ,RFPCD2
      USE YOMFP4   , ONLY : NAUX3FP  ,NGT03FP  ,NGT0FPB  ,NAUXFPB  ,
     &                      NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE PTRFP4   , ONLY : NFLDFPP  ,NFLDFPX
      USE YOMFP4L  , ONLY : NDYNFPL, NGT0FPL, NGT03FPL, NSPAFPL,
     &                      NSPDFPL,NAUX3FPL, NFLDFPL
      USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVABSV ,NLEVSTDF ,
     &            NLEVSHDF ,NLEVVORT ,LFPSP    ,LFPSU1   ,LFPSU2   ,
     &            LFIT2    ,LFIT3
      USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MAHS0    ,MATSI    ,
     &            MASDO    ,MADOU    ,MADOV    ,MAACT    ,MAFIS    
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMDYN   , ONLY : NLOSP
      USE YOMFPSC2 , ONLY : NFPROMAL ,NFPTBSRL 
      USE YOMRFPDS , ONLY : NRFPOS   ,MFPLSMO  ,MFPFISO  ,MFPCSTO  ,
     &                      MFPCSWO  ,MFPSDO   ,MFPRSTO  ,MFPRSWO  ,
     &                      MFPDSTO  ,MFPDSWO  ,MFPALBO  ,MFPEMIO  ,
     &                      MFPDEVO  ,MFPVEGO  ,MFPGZ0O  ,MFPANIO  ,
     &                      MFPDIRO  ,MFPIVEGO ,MFPRSMINO,MFPARGO  ,
     &                      MFPSABO  ,MFPD2O   ,MFPLAIO  ,MFPZ0HO  ,
     &                      MFPBSRO  ,MFPBAALO
      USE YOMPHY1 , ONLY  : RHOMAX 
      USE YOMPHY  , ONLY  : LHMTO
      USE YOMFPEZO, ONLY  : GFPAUXBUF,NLENAUXFPBL
      USE YOMCT0  , ONLY  : LMESSP
#ifdef DOC
!**** *FPFILLB*  - FULL-POS:
!               PREPARATION FOR BIPERIODICIZATION OF FULLPOS FIELDS
!               OR FIELDS IN E923
!               corrections before biperiodicization
!        EXPLICIT ARGUMENTS
!        --------------------
!                KST    :(input) first point of computation 
!                KEND   :(input) last point of computation
!                KFPROMA:(input) length of one field
!                KFPCT  :(input) packet number
!                KSTAFPB:(input) starting address in buffer
!                PFP    :(input) array to be biperiodicized (dyn or phys)
!                KDIM   :(input) max num of fields in PFP
!                PRFP   :(input) array of output climate fields
!                KSTAAUX:(input) starting address in aux buffer
!                PFPAUX :(input) array of auxilliary fields 
!                PCBUF1 :(output) corrected dyn or phys buffer
!                KLEN1  :(input) length of buffer
!                CDCONF :(input) 'D' for dyn 'P' for phys fields 'C' for e923
!                KIOFP  :(input) I/O scheme unit number
!                CDNAME:(input) array of names of climate fields in E923
!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     Calls SC2WRG, ACSOLW, CVLANISO
!     Is called by EPOS
!     AUTHOR.
!     -------
!        G. Radnoti

!     MODIFICATIONS.
!     --------------
!        980909 ORIGINAL
!        990315 D. Giard (Wdf,Wsf,ACSOLW)
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL(L)

      REAL PCBUF1(KLEN1)
      REAL PFP(KFPROMA,KDIM)
      REAL PRFP(NFPROMAL,NRFPOS)
      REAL PFPAUX(NFPROMAL,NFPVT0)
      CHARACTER*1 CDCONF
      CHARACTER CDNAME*16(KDIM)
      CHARACTER*16 CL2FIELD


      REAL ZWFC(NFPROMAL),ZWPMX(NFPROMAL),ZWSAT(NFPROMAL),
     &     ZWSMX(NFPROMAL),ZWWILT(NFPROMAL),ZFP(KFPROMA,KDIM)
      CHARACTER*7 CLLOCK
      
      INTERFACE
#include "sc2wrg.h"
      END INTERFACE
             
! Filling PCBUF1 with dynamical fields
      IF  (CDCONF.EQ.'D') THEN
!  Overwriting Ps by logPs
          ISPA2=NGT0FPL-NGT03FPL
          ISPA3=NSPAFPL-ISPA2
          ISPD =NSPDFPL
          IAUX3=NAUX3FPL
          DO JFLD=1,NDYNFPL
            IF ((JFLD.LE.ISPA3+ISPD).OR.
     &          (JFLD.GT.ISPA3+ISPD+ISPA2.AND.
     &           JFLD.LE.ISPA3+ISPD+ISPA2+IAUX3)) THEN
!             3D field: nothing to do
            ELSE
!             2D field: 
              IF(CNAM2DS(NFLDFPL(JFLD)).EQ.CNSP) 
     &        PFP(KST:KEND,JFLD)=LOG(PFP(KST:KEND,JFLD))               
            ENDIF
          ENDDO
       IF (LIOFPD) THEN
        IF (LMESSP) THEN
          CALL ABOR1(' FPFILLB: IO SCHEME NOT AVAILABLE WITH DM ')
        ENDIF
        IREADS=0
        CALL MIOBUFR(KIOFP,NIOBFFPD,ZDUM,ZDUM,NBLIOFPD)
        CALL MIOSREC(KIOFP,IREADS,0,NFPTBSRL,0,0)                
       ENDIF         
          CALL SC2WRG(NFPROMAL,KFPCT,NFPDYNB,KIOFP,NDGSAL,
     &     PCBUF1,KLEN1,KSTAFPB,1,LIOFPD,KST,KEND,
     &     NPCKFFPD,NEXPBFPD,PFP)
      ENDIF


! Filling PCBUF1 and PCBUF2 with physical fields + auxilliary surface fields + fluxes 

      IF (CDCONF.EQ.'P') THEN
        DO JFLD=1,NPHYFPB
          CL2FIELD=CNAMPDS(NFLDFPP(JFLD))
!  anomaly Ts-Ts*          
          IF (NFPCLI.GT.1.AND.CL2FIELD.EQ.CNST) THEN
             DO JROF=KST,KEND
              PFP(JROF,JFLD)=PFP(JROF,JFLD)-PRFP(JROF,MFPCSTO)
             ENDDO
          ENDIF
!  Tp-Ts or Tp-Ts*
          IF (CL2FIELD.EQ.CNDST) THEN
            IF (NFPCLI.LE.1) THEN
               IF (MATS0.LE.0)  
     &         CALL ABOR1
     &     (' Ts not in auxilliary, Tds requested!!, and NFPCLI<2')
              DO JROF=KST,KEND
                PFP(JROF,JFLD)=PFP(JROF,JFLD)-PFPAUX(JROF,MATS0)
              ENDDO      
            ELSE
              DO JROF=KST,KEND
                PFP(JROF,JFLD)=PFP(JROF,JFLD)-PRFP(JROF,MFPDSTO)                
              ENDDO
            ENDIF
          ENDIF            
! Ws/wsmax or anomaly of Ws/wsmax or ISBA
          IF (CL2FIELD.EQ.CNSSW) THEN
             Z1SWSX=1./WSXI
             IF (NFPCLI.LE.1) THEN
              DO JROF=KST,KEND
                PFP(JROF,JFLD)=PFP(JROF,JFLD)*Z1SWSX
              ENDDO                 
             ELSEIF (NFPCLI.EQ.2) THEN
              DO JROF=KST,KEND
                PFP(JROF,JFLD)=PFP(JROF,JFLD)*Z1SWSX
     &          -PRFP(JROF,MFPCSWO)                
              ENDDO               
             ELSE
              LLHMT=.FALSE.
              CLLOCK='ACSOLW '
              CALL ACSOLW(KST,KEND,NFPROMAL,PRFP(1,MFPARGO),
     &        PRFP(1,MFPD2O),PRFP(1,MFPLSMO),PRFP(1,MFPIVEGO),
     &        PRFP(1,MFPSABO),LLHMT,
     &        ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK) 
              DO JROF=KST,KEND
                PFP(JROF,JFLD)=PFP(JROF,JFLD)/ZWSMX(JROF)
     &          - PRFP(JROF,MFPCSWO)
              ENDDO                            
             ENDIF
          ENDIF
! Wsf or Wsf/Wsmax
          IF (CL2FIELD.EQ.CNFSSW) THEN
            IF (NFPCLI.GT.2) THEN
              LLHMT=.FALSE.
              CLLOCK='ACSOLW '
              CALL ACSOLW(KST,KEND,NFPROMAL,PRFP(1,MFPARGO),
     &        PRFP(1,MFPD2O),PRFP(1,MFPLSMO),PRFP(1,MFPIVEGO),
     &        PRFP(1,MFPSABO),LLHMT,
     &        ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK) 
              DO JROF=KST,KEND
                PFP(JROF,JFLD)=PFP(JROF,JFLD)/ZWSMX(JROF)
              ENDDO                            
            ENDIF
          ENDIF
! Wd/wdmax or anomaly of Wd/wdmax or ISBA          
          IF (CL2FIELD.EQ.CNDSW) THEN
            Z1SWDX=1./WDXI
            IF (NFPCLI.LE.1) THEN
              DO JROF=KST,KEND
                 PFP(JROF,JFLD)=PFP(JROF,JFLD)*Z1SWDX
              ENDDO 
            ELSEIF (NFPCLI.EQ.2) THEN
              DO JROF=KST,KEND 
                 PFP(JROF,JFLD)=PFP(JROF,JFLD)*Z1SWDX 
     &              - PRFP(JROF,MFPDSWO)
              ENDDO
            ELSE
              LLHMT=.FALSE.
              CLLOCK='ACSOLW '
              CALL ACSOLW(KST,KEND,NFPROMAL,PRFP(1,MFPARGO),
     &        PRFP(1,MFPD2O),PRFP(1,MFPLSMO),PRFP(1,MFPIVEGO),
     &        PRFP(1,MFPSABO),LLHMT,
     &        ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK) 
              DO JROF=KST,KEND
                PFP(JROF,JFLD)=PFP(JROF,JFLD)/ZWPMX(JROF)
     &           - PRFP(JROF,MFPDSWO)
              ENDDO                     
            ENDIF
          ENDIF
! Wdf or Wdf/Wdmax
          IF (CL2FIELD.EQ.CNFDSW) THEN
            IF (NFPCLI.GT.2) THEN
              LLHMT=.FALSE.
              CLLOCK='ACSOLW '
              CALL ACSOLW(KST,KEND,NFPROMAL,PRFP(1,MFPARGO),
     &        PRFP(1,MFPD2O),PRFP(1,MFPLSMO),PRFP(1,MFPIVEGO),
     &        PRFP(1,MFPSABO),LLHMT,
     &        ZWFC,ZWPMX,ZWSAT,ZWSMX,ZWWILT,CLLOCK) 
              DO JROF=KST,KEND
                PFP(JROF,JFLD)=PFP(JROF,JFLD)/ZWPMX(JROF)
              ENDDO                            
            ENDIF
          ENDIF
! Snow depth anomaly
          IF (CL2FIELD.EQ.CNSD.AND.NFPCLI.GT.1) THEN                        
              DO JROF=KST,KEND
                PFP(JROF,JFLD)=PFP(JROF,JFLD)
     &           - PRFP(JROF,MFPSDO)
              ENDDO                                                             
          ENDIF
          IF (CL2FIELD.EQ.'SURF.U.ANISO.DIR') THEN
! convolution of anisotropy&angle of sub-grid scale orography
            LLCONV=.TRUE.
            LLU=.TRUE.
            LLV=.FALSE.
            IF (NFPCLI.GE.1) THEN
             CALL CVLANISO(KST,KEND,NFPROMAL,LLCONV,LLU,LLV,
     &        PRFP(1,MFPANIO),PRFP(1,MFPDIRO),
     &        PFP(1,JFLD),ZDUMM,
     &        PRFP(1,MFPDEVO))
            ELSEIF (MADOU.GT.0.) THEN
              PFP(KST:KEND,JFLD)=PFPAUX(KST:KEND,MADOU)
            ELSE
             CALL ABOR1('subgrid orog. params not in clim and in aux')
            ENDIF                 
          ENDIF
          IF (CL2FIELD.EQ.'SURF.V.ANISO.DIR') THEN
! convolution of anisotropy&angle of sub-grid scale orography
            LLCONV=.TRUE.
            LLU=.FALSE.
            LLV=.TRUE.
            IF (NFPCLI.GE.1) THEN
             CALL CVLANISO(KST,KEND,NFPROMAL,LLCONV,LLU,LLV,
     &        PRFP(1,MFPANIO),PRFP(1,MFPDIRO),ZDUMM,
     &        PFP(1,JFLD),
     &        PRFP(1,MFPDEVO))
            ELSEIF (MADOV.GT.0) THEN
              PFP(KST:KEND,JFLD)=PFPAUX(KST:KEND,MADOV)
            ELSE
             CALL ABOR1('subgrid orog. params not in clim and in aux')
            ENDIF  
          ENDIF
          IF (CL2FIELD.EQ.'SURFHUMI.RELATIV') THEN
            IF (MAHS0.LE.0)
     &         CALL ABOR1(' HUs not in auxilliary')            
              DO JROF=KST,KEND
                PFP(JROF,IFLD)=PFPAUX(JROF,MAHS0)                
              ENDDO         
          ENDIF
        ENDDO
                
!  Instantaneous fluxes
        IFLD=MAX(0,NPHYFPB) + MAX(0,NCFUFPB)                 
        DO JFLD=1,NXFUFPB
          IFLD=IFLD+1
          CL2FIELD=CNAMXDS(NFLDFPP(IFLD))
! T2m-Ts
          IF (CL2FIELD.EQ.CNX2T.AND.LHMTO) THEN
            IF (MATS0.LE.0)
     &         CALL ABOR1(' Ts not in auxilliary for T2m')
            DO JROF=KST,KEND
              PFP(JROF,IFLD)=PFP(JROF,IFLD)-PFPAUX(JROF,MATS0)
            ENDDO          
          ENDIF 
!HU2m-HUs
          IF (CL2FIELD.EQ.CNX2RH.AND.LHMTO) THEN 
            
            IF (MAHS0.LE.0)
     &         CALL ABOR1(' HUs not in auxilliary for HU2m')            
              DO JROF=KST,KEND
                PFP(JROF,IFLD)=PFP(JROF,IFLD)-PFPAUX(JROF,MAHS0)
              ENDDO         
          ENDIF
        ENDDO        
        IF (LIOFPP) THEN
         IF (LMESSP) THEN
           CALL ABOR1(' FPFILLB: IO SCHEME NOT AVAILABLE WITH DM ')
         ENDIF
         IREADS=0
         CALL MIOBUFR(KIOFP,NIOBFFPP,ZDUM,ZDUM,NBLIOFPP)
         CALL MIOSREC(KIOFP,IREADS,0,NFPTBSRL,0,0)
        ENDIF
          
          CALL SC2WRG(NFPROMAL,KFPCT,NFPPHYB,KIOFP,NDGSAL,
     &     PCBUF1,KLEN1,KSTAFPB,1,LIOFPP,KST,KEND,
     &     NPCKFFPP,NEXPBFPP,PFP)        
        
! Fill auxilliary buffer
        DO JFLD=1,NFPVT0 
! Ts - Ts*                     
          IF (JFLD.EQ.MATS0.AND.NFPCLI.GT.1) THEN
             DO JROF=KST,KEND
               PFPAUX(JROF,JFLD)=PFPAUX(JROF,JFLD)-PRFP(JROF,MFPCSTO)
             ENDDO          
          ENDIF        
! convolution of anisotropy&angle of sub-grid scale orography
            IF (JFLD.EQ.MADOU) THEN
             LLCONV=.TRUE.
             LLU=.TRUE.
             LLV=.FALSE.
             IF (NFPCLI.GE.1) THEN
              CALL CVLANISO(KST,KEND,NFPROMAL,LLCONV,LLU,LLV,
     &        PRFP(1,MFPANIO),PRFP(1,MFPDIRO),
     &        PFPAUX(1,JFLD),ZDUMM,
     &        PRFP(1,MFPDEVO))
             ENDIF  
            ENDIF               
          IF (JFLD.EQ.MADOV) THEN
! convolution of anisotropy&angle of sub-grid scale orography
            LLCONV=.TRUE.
            LLU=.FALSE.
            LLV=.TRUE.
            IF (NFPCLI.GE.1) THEN
             CALL CVLANISO(KST,KEND,NFPROMAL,LLCONV,LLU,LLV,
     &        PRFP(1,MFPANIO),PRFP(1,MFPDIRO),ZDUMM,
     &        PFPAUX(1,JFLD),
     &        PRFP(1,MFPDEVO))
            ENDIF  
          ENDIF                            
        ENDDO   
          CALL SC2WRG(NFPROMAL,KFPCT,NFPVT0,IDUM,NDGSAL,
     &     GFPAUXBUF,NLENAUXFPBL,KSTAAUX,1,.FALSE.,KST,KEND,
     &     NPCKFFPP,NEXPBFPP,PFPAUX)
      ENDIF
      IF (CDCONF.EQ.'C') THEN

         IANI=-999
         IDIR=-999
         ISTO=-999
         DO JF1=1,KDIM
           IF (CDNAME(JF1).EQ.CNDST) THEN
             DO JF2=1,KDIM
               IF (CDNAME(JF2).EQ.CNST) THEN
!  Tp-Ts
                 DO JROF=KST,KEND
                   PFP(JROF,JF1)=PFP(JROF,JF1)-PFP(JROF,JF2)
                 ENDDO
               ENDIF
             ENDDO
           ENDIF
           IF (CDNAME(JF1).EQ.CNACOT) IANI=JF1
           IF (CDNAME(JF1).EQ.CNDPAT) IDIR=JF1
           IF (CDNAME(JF1).EQ.CNSDOG) ISTO=JF1
         ENDDO 
         IF (IANI.NE.-999.AND.IDIR.NE.-999.AND.ISTO.NE.-999) THEN
! convolution of anisotropy&angle of sub-grid scale orography
             ZFP=PFP
             LLCONV=.TRUE.
             LLU=.TRUE.
             LLV=.TRUE.
             CALL CVLANISO(KST,KEND,KFPROMA,
     &                   LLCONV,LLU,LLV,
     &                   ZFP(1,IANI),ZFP(1,IDIR),
     &                   PFP(1,IANI),PFP(1,IDIR),
     &                   PFP(1,ISTO))
        ENDIF
      ENDIF 
      RETURN
      END          
