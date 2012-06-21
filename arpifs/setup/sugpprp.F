      SUBROUTINE SUGPPRP


      USE YOMDIM   , ONLY : NFLEVG   ,LGPO3
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDPHY  , ONLY : NGPP     ,NVOC     ,NVSO     ,NVEG     ,
     &            NVSC     ,NVSG     ,NVRS     ,NVWV     ,NVXP     ,
     &            NVXP2    ,NCOC     ,NCSS     ,NCSV     ,NCSN     ,
     &            NCWV     ,NCXP     ,NVSF     ,NVCLIP   ,NVCLIV   ,
     &            NVCLIN   ,NVCLIA   ,NVCLIG   ,NVCLIU   ,NVRADF   ,
     &            NVEXTR   ,NVXTR2   ,NVDIAG   ,NCRADF   ,NCEXTR   ,
     &            NVCLIX   ,NPH0     ,NPH5     ,NPH9     ,NVCAN
      USE YOMNUD   , ONLY : NFNUDG   ,LNUDRM   ,LNUDSD   ,LNUDSM   ,
     &            LNUDST
      USE YOMCT0   , ONLY : NPRINTLEV,LOUTPUT
      USE YOMPHY   , ONLY : LMPHYS   ,LRAYFM   ,LRAYFM15
      USE YOEPHY   , ONLY : LEPHYS
      USE PTRGP0   , ONLY : MGP0     ,MOCEAN0  ,MSOILB0  ,MVEGET0  ,
     &            MSNOWC0  ,MSNOWG0  ,MRESVR0  ,MWAVES0  ,MEXTRP0  ,
     &            MXTRP20  ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,MTRENU0  ,
     &            MWRENU0  ,MCANRI0
      USE PTRGP9   , ONLY : MGP9     ,MOCEAN9  ,MSOILB9  ,MVEGET9  ,
     &            MSNOWC9  ,MSNOWG9  ,MRESVR9  ,MWAVES9  ,MEXTRP9  ,
     &            MXTRP29  ,MTSLNU9  ,MQLINU9  ,MFSNNU9  ,MTRENU9  ,
     &            MWRENU9
      USE PTRGP1   , ONLY : MOCEAN1  ,MSOILB1  ,MVEGET1  ,MSNOWC1  ,
     &            MSNOWG1  ,MRESVR1  ,MWAVES1  ,MEXTRP1  ,MXTRP21  ,
     &            MTSLNU1  ,MQLINU1  ,MFSNNU1  ,MTRENU1  ,MWRENU1
      USE PTRGP5   , ONLY : MGP5     ,MOCEAN5  ,MSOILB5  ,MVEGET5  ,
     &            MSNOWC5  ,MSNOWG5  ,MRESVR5  ,MWAVES5  ,MEXTRP5  ,
     &            MXTRP25  ,MTSLNU5  ,MQLINU5  ,MFSNNU5  ,MTRENU5  ,
     &            MWRENU5
      USE PTRGPD   , ONLY : MGPD     ,MVARSF   ,MVCLIP   ,MVCLIV   ,
     &            MVCLIN   ,MVCLIA   ,MVCLIG   ,MVCLIU   ,MVRADF   ,
     &            MVEXTRA  ,MVEXTR2  ,MVFZ0F   ,MVFZ0RLF ,MVFALBF  ,
     &            MVFALBSF ,MVFCONT  ,MVFEMISF ,MVFGETRL ,MVFITM   ,
     &            MVFSST   ,MVFVEG   ,MVFVRLAN ,MVFVRLDI ,MVFSIG   ,
     &            MVFASQ   ,MVFLZ0H  ,MVVIVEG  ,MVVRSMIN ,MVVARG   ,
     &            MVVSAB   ,MVVD2    ,MVVLAI   ,MVVHV    ,MVVZ0H   ,
     &            MVPTPC   ,MVPWPC   ,MVNTOP   ,MVNBAS   ,MVNACPR  ,
     &            MVNNEBH  ,MVAESEA  ,MVAELAN  ,MVAEURB  ,MVAEDES  ,
     &            MVGICFR  ,MVGSOUP  ,MVGIRUP  ,MVGCHSS  ,MVGEVAP  ,
     &            MVGTAUX  ,MVGTAUY  ,MVUST    ,MVUSM    ,MVURM    ,
     &            MVUSD    ,MVREMTD  ,MVREMTU  ,MVRTRSW  ,MVRCLFR  ,
     &            MVRCLLW  ,MVRCLIW  ,MVDIAG   ,MVDLSP   ,MVDCP    ,
     &            MVDSF    ,MVDBLD   ,MVDSSHF  ,MVDSLHF  ,MVDMSL   ,
     &            MVDTCC   ,MVD10U   ,MVD10V   ,MVD2T    ,MVD2D    ,
     &            MVDSSR   ,MVDSTR   ,MVDTSR   ,MVDTTR   ,MVDEWSS  ,
     &            MVDNSSS  ,MVDE     ,MVDCCC   ,MVDLCC   ,MVDMCC   ,
     &            MVDHCC   ,MVDLGWS  ,MVDMGWS  ,MVDGWD   ,MVDMX2T  ,
     &            MVDMN2T  ,MVDRO    ,MVDALB   ,MVDIEWSS ,MVDINSSS ,
     &            MVDISSHF ,MVDIE    ,MVDCSF   ,MVDLSSF  ,MVDZ0F   ,
     &            MVDLZ0H  ,MVDTCW   ,MVDTCWV  ,MVDTCO3  ,MVDSSRD  ,
     &            MVDSTRD  ,MVCLIX   ,MVXTSC   ,MVXSNO   ,MVXPWS   ,
     &            MVXSAB   ,MVXD2    ,
     &            MVXPWP   ,MVXORO   ,MVXTPC   ,MVXWPC
      USE PTRGPD5  , ONLY : MGPD5    ,MVARSF5  ,MVCLIP5  ,MVCLIV5  ,
     &            MVCLIN5  ,MVCLIA5  ,MVCLIG5  ,MVCLIU5  ,MVRADF5  ,
     &            MVEXTRA5 ,MVEXTR25 ,MVFZ0F5  ,MVFZ0RLF5,MVFALBF5 ,
     &            MVFALBSF5,MVFCONT5 ,MVFEMISF5,MVFGETRL5,MVFITM5  ,
     &            MVFSST5  ,MVFVEG5  ,MVFVRLAN5,MVFVRLDI5,MVFSIG5  ,
     &            MVFASQ5  ,MVFLZ0H5 ,MVVIVEG5 ,MVVRSMIN5,MVVARG5  ,
     &            MVVSAB5  ,MVVD25   ,MVVLAI5  ,MVVHV5   ,MVVZ0H5  ,
     &            MVPTPC5  ,MVPWPC5  ,MVNTOP5  ,MVNBAS5  ,MVNACPR5 ,
     &            MVNNEBH5 ,MVAESEA5 ,MVAELAN5 ,MVAEURB5 ,MVAEDES5 ,
     &            MVGICFR5 ,MVGSOUP5 ,MVGIRUP5 ,MVGCHSS5 ,MVGEVAP5 ,
     &            MVGTAUX5 ,MVGTAUY5 ,MVUST5   ,MVUSM5   ,MVURM5   ,
     &            MVUSD5   ,MVREMTD5 ,MVREMTU5 ,MVRTRSW5 ,MVRCLFR5 ,
     &            MVRCLLW5 ,MVRCLIW5

#ifdef DOC

!**** *SUGPPRP* - Initialize relative pointers for physics arrays

!     Purpose.
!     --------
!           Initialize the relative pointers in PTRGP0, PTRGP9
!           PTRGP5,PTRGP1,PTRGPD and PTRGPD5 used to calculate
!           the absolute pointers in the grid-point calculations.

!**   Interface.
!     ----------
!        *CALL* *SUGPPRP*

!        Explicit arguments : None
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-08-01
!        Modified 93-12-06 by Ph. Dandin : FMR scheme with MF physics
!        Modified 94-03-04 by R. El Khatib : auxilary climatological fields
!        Modified 94-09-05 by M. Deque : aerosols
!        Modified 94-06-16 by R. El Khatib (check initializations of pointers
!                                            for post-processing)
!        Modified 94-10-07 by EB and DG : implementation of ISBA
!        Modified 95-01-13 by H. Douville : snow parameterization
!        Modified 95-04-26 by M. Deque : ice coupler
!        Modified 95-11-24 by M. Deque : subgrid ocean
!        Modified 96-07-01 by M. Deque : nudging
!        Modified 97-05-01 by M. Deque : frozen FMR
!        Modified 97-07-23 by Cristina Madeira (ISBA Fields in FULL-POS)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------
!*      1.  COMPUTE RELATIVE POINTERS FOR SURFACE PROGNOSTIC VAR.
!           ----------------------------------------------------

      INDEF=-999999
      IPTR=1
      MGP0=IPTR
      IF(NPH9.EQ.1) THEN
        MGP9=IPTR + NGPP*NPH0
      ELSE
        MGP9=INDEF
      ENDIF
      IF(NPH5.EQ.1) THEN
        MGP5=IPTR
      ELSE
        MGP5=INDEF
      ENDIF

!*    1.1    OCEAN

      IF(NVOC.GT.0.AND.NCOC.GT.0) THEN
        MOCEAN0=IPTR
        IPTR=IPTR+NVOC*NCOC
      ELSE
        MOCEAN0=INDEF
      ENDIF
      MOCEAN9=MOCEAN0 + NGPP
      MOCEAN5=MOCEAN0
      MOCEAN1=MOCEAN0

!*    1.2    SOILB

      IF(NVSO.GT.0.AND.NCSS.GT.0) THEN
        MSOILB0=IPTR
        IPTR=IPTR+NVSO*NCSS
      ELSE
        MSOILB0=INDEF
      ENDIF
      MSOILB9=MSOILB0 + NGPP
      MSOILB5=MSOILB0
      MSOILB1=MSOILB0

      MTSLNU0=MSOILB0
      MTSLNU9=MTSLNU0 + NGPP
      MTSLNU5=MTSLNU0
      MTSLNU1=MTSLNU0
      IF(NVSO.GT.1) THEN
        MQLINU0=MSOILB0+NCSS
      ELSE
        MQLINU0=INDEF
      ENDIF
      MQLINU9=MQLINU0 + NGPP
      MQLINU5=MQLINU0
      MQLINU1=MQLINU0

!*    1.3    VEGET

      IF(NVEG.GT.0.AND.NCSV.GT.0) THEN
        MVEGET0=IPTR
        IPTR=IPTR+NVEG*NCSV
      ELSE
        MVEGET0=INDEF
      ENDIF
      MVEGET9=MVEGET0 + NGPP
      MVEGET5=MVEGET0
      MVEGET1=MVEGET0

!*    1.4    SNOWC

      IF(NVSC.GT.0.AND.NCSN.GT.0) THEN
        MSNOWC0=IPTR
        IPTR=IPTR+NVSC*NCSN
      ELSE
        MSNOWC0=INDEF
      ENDIF
      MSNOWC9=MSNOWC0 + NGPP
      MSNOWC5=MSNOWC0
      MSNOWC1=MSNOWC0

!*    1.5    SNOWG

      IF(NVSG.GT.0) THEN
        MSNOWG0=IPTR
        IPTR=IPTR+NVSG
      ELSE
        MSNOWG0=INDEF
      ENDIF
      MSNOWG9=MSNOWG0 + NGPP
      MSNOWG5=MSNOWG0
      MSNOWG1=MSNOWG0

      MFSNNU0=MSNOWG0
      MFSNNU9=MFSNNU0 + NGPP
      MFSNNU5=MFSNNU0
      MFSNNU1=MFSNNU0

!*    1.6    RESVR

      IF(NVRS.GT.0) THEN
        MRESVR0=IPTR
        IPTR=IPTR+NVRS
      ELSE
        MRESVR0=INDEF
      ENDIF
      MRESVR9=MRESVR0 + NGPP
      MRESVR5=MRESVR0
      MRESVR1=MRESVR0

      MTRENU0=MRESVR0
      MTRENU9=MTRENU0 + NGPP
      MTRENU5=MTRENU0
      MTRENU1=MTRENU0
      IF(NVRS.GT.1) THEN
        MWRENU0=MRESVR0+1
      ELSE
        MWRENU0=INDEF
      ENDIF
      MWRENU9=MWRENU0 + NGPP
      MWRENU5=MWRENU0
      MWRENU1=MWRENU0

!*    1.7    WAVES

      IF(NVWV.GT.0.AND.NCWV.GT.0) THEN
        MWAVES0=IPTR
        IPTR=IPTR+NVWV*NCWV
      ELSE
        MWAVES0=INDEF
      ENDIF
      MWAVES9=MWAVES0 + NGPP
      MWAVES5=MWAVES0
      MWAVES1=MWAVES0

!*    1.8    EXTRP

      IF(NVXP.GT.0.AND.NCXP.GT.0) THEN
        MEXTRP0=IPTR
        IPTR=IPTR+NVXP*NCXP
      ELSE
        MEXTRP0=INDEF
      ENDIF
      MEXTRP9=MEXTRP0 + NGPP
      MEXTRP5=MEXTRP0
      MEXTRP1=MEXTRP0

!*    1.9    XTRP2

      IF (NVXP2.GT.0) THEN
        MXTRP20=IPTR
        IPTR=IPTR+NVXP2
      ELSE
        MXTRP20=INDEF
      ENDIF
      MXTRP29=MXTRP20 + NGPP
      MXTRP25=MXTRP20
      MXTRP21=MXTRP20

!*    1.10   CANRI

      IF (NVCAN.GT.0 ) THEN
        MCANRI0=IPTR
        IPTR=IPTR+NVCAN
      ELSE
        MCANRI0=INDEF
      ENDIF

!     ------------------------------------------------------------------
!*      2.  COMPUTE RELATIVE POINTERS FOR SURFACE CLIM. VAR.
!           ------------------------------------------------

      IPTR=NGPP*(NPH0+NPH9) + 1
      MGPD=IPTR
      IF(NPH5.EQ.1) THEN
        MGPD5=NGPP + 1
      ELSE
        MGPD5=INDEF
      ENDIF
      I5DIFF=MGPD5-MGPD

!*    2.1    VARSF

      IF(NVSF.GT.0) THEN
        MVARSF  =IPTR
      ELSE
        MVARSF  =INDEF
      ENDIF
      MVARSF5 = MVARSF+I5DIFF
      IF(NVSF.GE.1) THEN
        MVFZ0F  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVFZ0F  = INDEF
      ENDIF
      MVFZ0F5  = MVFZ0F+I5DIFF
      IF(NVSF.GE.2) THEN
        MVFALBF = IPTR
        IPTR    = IPTR+1
      ELSE
        MVFALBF = INDEF
      ENDIF
      MVFALBF5 = MVFALBF+I5DIFF
      IF(NVSF.GE.3) THEN
        MVFEMISF= IPTR
        IPTR    = IPTR+1
      ELSE
        MVFEMISF= INDEF
      ENDIF
      MVFEMISF5= MVFEMISF+I5DIFF
      IF(NVSF.GE.4) THEN
        MVFGETRL= IPTR
        IPTR    = IPTR+1
      ELSE
        MVFGETRL= INDEF
      ENDIF
      MVFGETRL5= MVFGETRL+I5DIFF
      IF(NVSF.GE.5) THEN
        MVFITM  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVFITM  = INDEF
      ENDIF
      MVFITM5  = MVFITM  +I5DIFF
      IF(NVSF.GE.6) THEN
        MVFVEG  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVFVEG  = INDEF
      ENDIF
      MVFVEG5  = MVFVEG  +I5DIFF
      IF(NVSF.GE.7) THEN
        MVFVRLAN= IPTR
        IPTR    = IPTR+1
      ELSE
        MVFVRLAN= INDEF
      ENDIF
      MVFVRLAN5= MVFVRLAN+I5DIFF
      IF(NVSF.GE.8) THEN
        MVFVRLDI= IPTR
        IPTR    = IPTR+1
      ELSE
        MVFVRLDI= INDEF
      ENDIF
      MVFVRLDI5= MVFVRLDI+I5DIFF
      IF(LEPHYS.AND.NVSF.GE.9) THEN
        MVFSIG  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVFSIG  = INDEF
      ENDIF
      MVFSIG5    = MVFSIG+I5DIFF

      IF(LMPHYS.AND.NVSF.GE.9) THEN
        MVFZ0RLF=IPTR
        IPTR    =IPTR+1
      ELSE
        MVFZ0RLF=INDEF
      ENDIF
      MVFZ0RLF5= MVFZ0RLF+I5DIFF

      IF(LMPHYS.AND.NVSF.GE.10) THEN
        MVFALBSF=IPTR
        IPTR    =IPTR+1
      ELSE
        MVFALBSF=INDEF
      ENDIF
      MVFALBSF5= MVFALBSF+I5DIFF

      IF(LMPHYS.AND.NVSF.GE.11) THEN
        MVFCONT=IPTR
        IPTR    =IPTR+1
      ELSE
        MVFCONT=INDEF
      ENDIF
      MVFCONT5= MVFCONT+I5DIFF

      IF(LMPHYS.AND.NVSF.GE.12) THEN
        MVFSST=IPTR
        IPTR    =IPTR+1
      ELSE
        MVFSST=INDEF
      ENDIF
      MVFSST5= MVFSST+I5DIFF

      IF(LEPHYS.AND.NVSF.GE.10) THEN
        MVFASQ  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVFASQ  = INDEF
      ENDIF
      MVFASQ5  = MVFASQ+I5DIFF
      IF(LEPHYS.AND.NVSF.GE.11) THEN
        MVFLZ0H = IPTR
        IPTR    = IPTR+1
      ELSE
        MVFLZ0H = INDEF
      ENDIF
      MVFLZ0H5 = MVFLZ0H+I5DIFF

!*    2.2    VCLIP

      IPTR=MGPD+NVSF
      IF(NVCLIP.GT.0) THEN
        MVCLIP  = IPTR
      ELSE
        MVCLIP  = INDEF
      ENDIF
      MVCLIP5  = MVCLIP  +I5DIFF
      IF(NVCLIP.GE.1) THEN
        MVPTPC  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVPTPC  = INDEF
      ENDIF
      MVPTPC5  = MVPTPC  +I5DIFF
      IF(NVCLIP.GE.2) THEN
        MVPWPC  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVPWPC  = INDEF
      ENDIF
      MVPWPC5  = MVPWPC  +I5DIFF

!*    2.3    VCLIV

      IPTR=MGPD+(NVSF+NVCLIP)
      IF(NVCLIV.GT.0) THEN
        MVCLIV  = IPTR
      ELSE
        MVCLIV  = INDEF
      ENDIF
      MVCLIV5  = MVCLIV  +I5DIFF
      IF(NVCLIV.GE.1) THEN
        MVVIVEG = IPTR
        IPTR    = IPTR+1
      ELSE
        MVVIVEG = INDEF
      ENDIF
      MVVIVEG5 = MVVIVEG +I5DIFF
      IF(NVCLIV.GE.2) THEN
        MVVRSMIN= IPTR
        IPTR    = IPTR+1
      ELSE
        MVVRSMIN= INDEF
      ENDIF
      MVVRSMIN5= MVVRSMIN+I5DIFF
      IF(NVCLIV.GE.3) THEN
        MVVARG  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVVARG  = INDEF
      ENDIF
      MVVARG5  = MVVARG  +I5DIFF
      IF(NVCLIV.GE.4) THEN
        MVVSAB  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVVSAB  = INDEF
      ENDIF
      MVVSAB5  = MVVSAB  +I5DIFF
      IF(NVCLIV.GE.5) THEN
        MVVD2   = IPTR
        IPTR    = IPTR+1
      ELSE
        MVVD2   = INDEF
      ENDIF
      MVVD25   = MVVD2   +I5DIFF
      IF(NVCLIV.GE.6) THEN
        MVVLAI  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVVLAI  = INDEF
      ENDIF
      MVVLAI5  = MVVLAI  +I5DIFF
      IF(NVCLIV.GE.7) THEN
        MVVHV   = IPTR
        IPTR    = IPTR+1
      ELSE
        MVVHV   = INDEF
      ENDIF
      MVVHV5   = MVVHV   +I5DIFF
      IF(NVCLIV.GE.8) THEN
        MVVZ0H  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVVZ0H  = INDEF
      ENDIF
      MVVZ0H5  = MVVZ0H  +I5DIFF

!*    2.4    VCLIN

      IPTR=MGPD+(NVSF+NVCLIP+NVCLIV)
      IF(NVCLIN.GE.1) THEN
        MVCLIN  = IPTR
      ELSE
        MVCLIN  = INDEF
      ENDIF
      MVCLIN5  = MVCLIN  +I5DIFF
      IF(LEPHYS.AND.NVCLIN.GE.1) THEN
        MVNTOP  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVNTOP  = INDEF
      ENDIF
      MVNTOP5  = MVNTOP  +I5DIFF
      IF(LEPHYS.AND.NVCLIN.GE.2) THEN
        MVNBAS  = IPTR
        IPTR    = IPTR+1
      ELSE
        MVNBAS  = INDEF
      ENDIF
      MVNBAS5  = MVNBAS  +I5DIFF
      IF(LEPHYS.AND.NVCLIN.GE.3) THEN
        MVNACPR = IPTR
        IPTR    = IPTR+1
      ELSE
        MVNACPR = INDEF
      ENDIF
      MVNACPR5 = MVNACPR +I5DIFF
      IF(LMPHYS.AND.NVCLIN.GE.1) THEN
        MVNNEBH = IPTR
        IPTR    = IPTR+1
      ELSE
        MVNNEBH = INDEF
      ENDIF
      MVNNEBH5 = MVNNEBH +I5DIFF

!*    2.41   VCLIA

      IPTR=MGPD+(NVSF+NVCLIP+NVCLIV+NVCLIN)
      IF(NVCLIA.GE.1) THEN
        MVCLIA=IPTR
      ELSE
        MVCLIA=INDEF
      ENDIF
      MVCLIA5  = MVCLIA  +I5DIFF
      IF(NVCLIA.GE.1) THEN
        MVAESEA=IPTR
        IPTR=IPTR+1
      ELSE
        MVAESEA=INDEF
      ENDIF
      MVAESEA5  = MVAESEA  +I5DIFF
      IF(NVCLIA.GE.2) THEN
        MVAELAN=IPTR
        IPTR=IPTR+1
      ELSE
        MVAELAN=INDEF
      ENDIF
      MVAELAN5  = MVAELAN  +I5DIFF
      IF(NVCLIA.GE.3) THEN
        MVAEURB=IPTR
        IPTR=IPTR+1
      ELSE
        MVAEURB=INDEF
      ENDIF
      MVAEURB5  = MVAEURB  +I5DIFF
      IF(NVCLIA.GE.4) THEN
        MVAEDES=IPTR
        IPTR=IPTR+1
      ELSE
        MVAEDES=INDEF
      ENDIF
      MVAEDES5  = MVAEDES  +I5DIFF

!*    2.42   VCLIG

      IPTR=MGPD+(NVSF+NVCLIP+NVCLIV+NVCLIN+NVCLIA)
      IF(NVCLIG.GE.1) THEN
        MVCLIG=IPTR
      ELSE
        MVCLIG=INDEF
      ENDIF
      MVCLIG5  = MVCLIG  +I5DIFF
      IF(NVCLIG.GE.1) THEN
        MVGICFR=IPTR
        IPTR=IPTR+1
      ELSE
        MVGICFR=INDEF
      ENDIF
      MVGICFR5  = MVGICFR  +I5DIFF
      IF(NVCLIG.GE.2) THEN
        MVGSOUP=IPTR
        IPTR=IPTR+1
      ELSE
        MVGSOUP=INDEF
      ENDIF
      MVGSOUP5  = MVGSOUP  +I5DIFF
      IF(NVCLIG.GE.3) THEN
        MVGIRUP=IPTR
        IPTR=IPTR+1
      ELSE
        MVGIRUP=INDEF
      ENDIF
      MVGIRUP5  = MVGIRUP  +I5DIFF
      IF(NVCLIG.GE.4) THEN
        MVGCHSS=IPTR
        IPTR=IPTR+1
      ELSE
        MVGCHSS=INDEF
      ENDIF
      MVGCHSS5  = MVGCHSS  +I5DIFF
      IF(NVCLIG.GE.5) THEN
        MVGEVAP=IPTR
        IPTR=IPTR+1
      ELSE
        MVGEVAP=INDEF
      ENDIF
      MVGEVAP5  = MVGEVAP  +I5DIFF
      IF(NVCLIG.GE.6) THEN
        MVGTAUX=IPTR
        IPTR=IPTR+1
      ELSE
        MVGTAUX=INDEF
      ENDIF
      MVGTAUX5  = MVGTAUX  +I5DIFF
      IF(NVCLIG.GE.7) THEN
        MVGTAUY=IPTR
        IPTR=IPTR+1
      ELSE
        MVGTAUY=INDEF
      ENDIF
      MVGTAUY5  = MVGTAUY  +I5DIFF

!*    2.43   VCLIU

      IPTR=MGPD+(NVSF+NVCLIP+NVCLIV+NVCLIN+NVCLIA+NVCLIG)
      IF(NVCLIU.GE.1) THEN
        MVCLIU=IPTR
      ELSE
        MVCLIU=INDEF
      ENDIF
      MVCLIU5  = MVCLIU  +I5DIFF
      IF(LNUDST) THEN
        MVUST=IPTR
        IPTR=IPTR+NFNUDG
      ELSE
        MVUST=INDEF
      ENDIF
      MVUST5  = MVUST  +I5DIFF
      IF(LNUDSM) THEN
        MVUSM=IPTR
        IPTR=IPTR+NFNUDG
      ELSE
        MVUSM=INDEF
      ENDIF
      MVUSM5  = MVUSM  +I5DIFF
      IF(LNUDRM) THEN
        MVURM=IPTR
        IPTR=IPTR+NFNUDG
      ELSE
        MVURM=INDEF
      ENDIF
      MVURM5  = MVURM  +I5DIFF
      IF(LNUDSD) THEN
        MVUSD=IPTR
        IPTR=IPTR+NFNUDG
      ELSE
        MVUSD=INDEF
      ENDIF
      MVUSD5  = MVUSD  +I5DIFF

!*    2.5    VRADF

      IPTR=MGPD+(NVSF+NVCLIP+NVCLIV+NVCLIN+NVCLIA+NVCLIG+NVCLIU)
      IF(NVRADF.GT.0.AND.NCRADF.GT.0) THEN
        MVRADF  = IPTR
      ELSE
        MVRADF  = INDEF
      ENDIF
      MVRADF5  = MVRADF  +I5DIFF
      IF((LEPHYS.OR.(LMPHYS.AND.(LRAYFM.OR.LRAYFM15))).AND.
     &    NVRADF.GE.1.AND.NCRADF.GE.(NFLEVG+1)) THEN
        MVREMTD = IPTR
        IPTR    = IPTR+NCRADF
      ELSE
        MVREMTD = INDEF
      ENDIF
      MVREMTD5 = MVREMTD +I5DIFF
      IF((LEPHYS.OR.(LMPHYS.AND.(LRAYFM.OR.LRAYFM15))).AND.
     &    NVRADF.GE.2.AND.NCRADF.GE.(NFLEVG+1)) THEN
        MVREMTU = IPTR
        IPTR    = IPTR+NCRADF
      ELSE
        MVREMTU = INDEF
      ENDIF
      MVREMTU5 = MVREMTU +I5DIFF
      IF((LEPHYS.OR.(LMPHYS.AND.(LRAYFM.OR.LRAYFM15))).AND.
     &    NVRADF.GE.3.AND.NCRADF.GE.(NFLEVG+1)) THEN
        MVRTRSW = IPTR
        IPTR    = IPTR+NCRADF
      ELSE
        MVRTRSW = INDEF
      ENDIF
      MVRTRSW5 = MVRTRSW +I5DIFF
      IF((LEPHYS.OR.(LMPHYS.AND.(LRAYFM.OR.LRAYFM15))).AND.
     &    NVRADF.GE.4.AND.NCRADF.GE.(NFLEVG+1)) THEN
        MVRCLFR = IPTR
        IPTR    = IPTR+NCRADF
      ELSE
        MVRCLFR = INDEF
      ENDIF
      MVRCLFR5 = MVRCLFR +I5DIFF
      IF((LEPHYS.OR.(LMPHYS.AND.(LRAYFM.OR.LRAYFM15))).AND.
     &    NVRADF.GE.5.AND.NCRADF.GE.(NFLEVG+1)) THEN
        MVRCLLW = IPTR
        IPTR    = IPTR+NCRADF
      ELSE
        MVRCLLW = INDEF
      ENDIF
      MVRCLLW5 = MVRCLLW +I5DIFF
      IF((LEPHYS.OR.(LMPHYS.AND.(LRAYFM.OR.LRAYFM15))).AND.
     &    NVRADF.GE.6.AND.NCRADF.GE.(NFLEVG+1)) THEN
        MVRCLIW = IPTR
        IPTR    = IPTR+NCRADF
      ELSE
        MVRCLIW = INDEF
      ENDIF
      MVRCLIW5 = MVRCLIW +I5DIFF

!*    2.6    VEXTRA

      IPTR=MGPD+(NVSF+NVCLIP+NVCLIV+NVCLIN+NVCLIA+NVCLIG+NVCLIU+
     &     NVRADF*NCRADF)
      IF(NVEXTR.GT.0.AND.NCEXTR.GT.0) THEN
        MVEXTRA = IPTR
      ELSE
        MVEXTRA = INDEF
      ENDIF
      MVEXTRA5 = MVEXTRA +I5DIFF

!*    2.7    VEXTR2

      IPTR=MGPD+(NVSF+NVCLIP+NVCLIV+NVCLIN+NVCLIA+NVCLIG+NVCLIU+
     &     NVRADF*NCRADF+NVEXTR*NCEXTR)
      IF(NVXTR2.GT.0) THEN
        MVEXTR2 = IPTR
      ELSE
        MVEXTR2 = INDEF
      ENDIF
      MVEXTR25 = MVEXTR2 +I5DIFF

!*    2.8    VDIAG

      IPTR=MGPD+(NVSF+NVCLIP+NVCLIV+NVCLIN+NVCLIA+NVCLIG+NVCLIU+
     &     NVRADF*NCRADF+NVEXTR*NCEXTR+NVXTR2)
      IF(NVDIAG.GE.38) THEN
        MVDIAG  = IPTR
        MVDLSP  = IPTR
        IPTR    = IPTR + 1
        MVDCP   = IPTR
        IPTR    = IPTR + 1
        MVDSF   = IPTR
        IPTR    = IPTR + 1
        MVDBLD  = IPTR
        IPTR    = IPTR + 1
        MVDSSHF = IPTR
        IPTR    = IPTR + 1
        MVDSLHF = IPTR
        IPTR    = IPTR + 1
        MVDMSL  = IPTR
        IPTR    = IPTR + 1
        MVDTCC  = IPTR
        IPTR    = IPTR + 1
        MVD10U  = IPTR
        IPTR    = IPTR + 1
        MVD10V  = IPTR
        IPTR    = IPTR + 1
        MVD2T   = IPTR
        IPTR    = IPTR + 1
        MVD2D   = IPTR
        IPTR    = IPTR + 1
        MVDSSR  = IPTR
        IPTR    = IPTR + 1
        MVDSTR  = IPTR
        IPTR    = IPTR + 1
        MVDTSR  = IPTR
        IPTR    = IPTR + 1
        MVDTTR  = IPTR
        IPTR    = IPTR + 1
        MVDEWSS = IPTR
        IPTR    = IPTR + 1
        MVDNSSS = IPTR
        IPTR    = IPTR + 1
        MVDE    = IPTR
        IPTR    = IPTR + 1
        MVDCCC  = IPTR
        IPTR    = IPTR + 1
        MVDLCC  = IPTR
        IPTR    = IPTR + 1
        MVDMCC  = IPTR
        IPTR    = IPTR + 1
        MVDHCC  = IPTR
        IPTR    = IPTR + 1
        MVDLGWS = IPTR
        IPTR    = IPTR + 1
        MVDMGWS = IPTR
        IPTR    = IPTR + 1
        MVDGWD  = IPTR
        IPTR    = IPTR + 1
        MVDMX2T = IPTR
        IPTR    = IPTR + 1
        MVDMN2T = IPTR
        IPTR    = IPTR + 1
        MVDRO   = IPTR
        IPTR    = IPTR + 1
        MVDALB  = IPTR
        IPTR    = IPTR + 1
        MVDIEWSS= IPTR
        IPTR    = IPTR + 1
        MVDINSSS= IPTR
        IPTR    = IPTR + 1
        MVDISSHF= IPTR
        IPTR    = IPTR + 1
        MVDIE   = IPTR
        IPTR    = IPTR + 1
        MVDCSF  = IPTR
        IPTR    = IPTR + 1
        MVDLSSF = IPTR
        IPTR    = IPTR + 1
        MVDZ0F  = IPTR
        IPTR    = IPTR + 1
        MVDLZ0H = IPTR
        IPTR    = IPTR + 1
        MVDTCW  = IPTR
        IPTR    = IPTR + 1
        MVDTCWV = IPTR
        IPTR    = IPTR + 1
        MVDSSRD = IPTR
        IPTR    = IPTR + 1
        MVDSTRD = IPTR
        IPTR    = IPTR + 1
        IF(LGPO3) THEN
          MVDTCO3 = IPTR
          IPTR    = IPTR + 1
        ENDIF
      ELSE
        MVDIAG  = INDEF
        MVDLSP  = INDEF
        MVDCP   = INDEF
        MVDSF   = INDEF
        MVDBLD  = INDEF
        MVDSSHF = INDEF
        MVDSLHF = INDEF
        MVDMSL  = INDEF
        MVDTCC  = INDEF
        MVD10U  = INDEF
        MVD10V  = INDEF
        MVD2T   = INDEF
        MVD2D   = INDEF
        MVDSSR  = INDEF
        MVDSTR  = INDEF
        MVDTSR  = INDEF
        MVDTTR  = INDEF
        MVDEWSS = INDEF
        MVDNSSS = INDEF
        MVDE    = INDEF
        MVDCCC  = INDEF
        MVDLCC  = INDEF
        MVDMCC  = INDEF
        MVDHCC  = INDEF
        MVDLGWS = INDEF
        MVDMGWS = INDEF
        MVDGWD  = INDEF
        MVDMX2T = INDEF
        MVDMN2T = INDEF
        MVDRO   = INDEF
        MVDALB  = INDEF
        MVDIEWSS= INDEF
        MVDINSSS= INDEF
        MVDISSHF= INDEF
        MVDIE   = INDEF
        MVDCSF  = INDEF
        MVDLSSF = INDEF
        MVDZ0F  = INDEF
        MVDLZ0H = INDEF
        MVDTCW  = INDEF
        MVDTCWV = INDEF
        MVDTCO3 = INDEF
        MVDSSRD = INDEF
        MVDSTRD = INDEF
      ENDIF

!*    2.9    VCLIX

      IPTR=MGPD+(NVSF+NVCLIP+NVCLIV+NVCLIN+NVCLIA+NVCLIG+NVCLIU+
     &     NVRADF*NCRADF+NVEXTR*NCEXTR+NVXTR2+NVDIAG)
      IF(NVCLIX.GT.0) THEN
        MVCLIX  = IPTR
      ELSE
        MVCLIX  = INDEF
      ENDIF
      IF(NVCLIX.GE.1) THEN
        MVXORO  = IPTR
        IPTR    = IPTR + 1
      ELSE
        MVXORO  = INDEF
      ENDIF
      IF(NVCLIX.GE.2) THEN
        MVXTSC  = IPTR
        IPTR    = IPTR + 1
      ELSE
        MVXTSC  = INDEF
      ENDIF
      IF(NVCLIX.GE.3) THEN
        MVXPWS  = IPTR
        IPTR    = IPTR + 1
      ELSE
        MVXPWS  = INDEF
      ENDIF
      IF(NVCLIX.GE.4) THEN
        MVXPWP  = IPTR
        IPTR    = IPTR + 1
      ELSE
        MVXPWP  = INDEF
      ENDIF
      IF(NVCLIX.GE.5) THEN
        MVXSNO  = IPTR
        IPTR    = IPTR + 1
      ELSE
        MVXSNO  = INDEF
      ENDIF
      IF(NVCLIX.GE.6) THEN
        MVXTPC  = IPTR
        IPTR    = IPTR + 1
      ELSE
        MVXTPC  = INDEF
      ENDIF
      IF(LEPHYS) THEN
        IF(NVCLIX.GE.7) THEN
          MVXWPC  = IPTR
          IPTR    = IPTR + 1
        ELSE
          MVXWPC  = INDEF
        ENDIF
      ELSE
        MVXWPC  = INDEF
        IF(NVCLIX.GE.7) THEN
          MVXSAB  = IPTR
          IPTR    = IPTR + 1
        ELSE 
          MVXSAB  = INDEF
        ENDIF
      ENDIF
      IF(NVCLIX.GE.8) THEN
        MVXD2   = IPTR
        IPTR    = IPTR + 1
      ELSE
        MVXD2   = INDEF
      ENDIF

!     ------------------------------------------------------------------
!*      3.  PRINTS
!           ------

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        I=NULOUT
        WRITE(I,'('' SUGPPRP PRINTS'')')

        WRITE(I,'('' MGP0    ='',I8,'' MGP9    ='',I8,'' MGPD    ='',
     &            I8)')  MGP0,MGP9,MGPD
        WRITE(I,'('' MOCEAN0 ='',I8,'' MOCEAN9 ='',I8,'' MOCEAN1 ='',
     &            I8)')  MOCEAN0,MOCEAN9,MOCEAN1
        WRITE(I,'('' MSOILB0 ='',I8,'' MSOILB9 ='',I8,'' MSOILB1 ='',
     &            I8)')  MSOILB0,MSOILB9,MSOILB1
        WRITE(I,'('' MTSLNU0 ='',I8,'' MTSLNU9 ='',I8,'' MTSLNU1 ='',
     &            I8)')  MTSLNU0,MTSLNU9,MTSLNU1
        WRITE(I,'('' MQLINU0 ='',I8,'' MQLINU9 ='',I8,'' MQLINU1 ='',
     &            I8)')  MQLINU0,MQLINU9,MQLINU1
        WRITE(I,'('' MVEGET0 ='',I8,'' MVEGET9 ='',I8,'' MVEGET1 ='',
     &            I8)')  MVEGET0,MVEGET9,MVEGET1
        WRITE(I,'('' MSNOWC0 ='',I8,'' MSNOWC9 ='',I8,'' MSNOWC1 ='',
     &            I8)')  MSNOWC0,MSNOWC9,MSNOWC1
        WRITE(I,'('' MSNOWG0 ='',I8,'' MSNOWG9 ='',I8,'' MSNOWG1 ='',
     &            I8)')  MSNOWG0,MSNOWG9,MSNOWG1
        WRITE(I,'('' MRESVR0 ='',I8,'' MRESVR9 ='',I8,'' MRESVR1 ='',
     &            I8)')  MRESVR0,MRESVR9,MRESVR1
        WRITE(I,'('' MTRENU0 ='',I8,'' MTRENU9 ='',I8,'' MTRENU1 ='',
     &            I8)')  MTRENU0,MTRENU9,MTRENU1
        WRITE(I,'('' MWRENU0 ='',I8,'' MWRENU9 ='',I8,'' MWRENU1 ='',
     &            I8)')  MWRENU0,MWRENU9,MWRENU1
        WRITE(I,'('' MWAVES0 ='',I8,'' MWAVES9 ='',I8,'' MWAVES1 ='',
     &            I8)')  MWAVES0,MWAVES9,MWAVES1
        WRITE(I,'('' MEXTRP0 ='',I8,'' MEXTRP9 ='',I8,'' MEXTRP1 ='',
     &            I8)')  MEXTRP0,MEXTRP9,MEXTRP1
        WRITE(I,'('' MXTRP20 ='',I8,'' MXTRP29 ='',I8,'' MXTRP21 ='',
     &            I8)')  MXTRP20,MXTRP29,MXTRP21
        WRITE(I,'('' MCANRI0 ='',I8)')  MCANRI0

        WRITE(I,'('' MVARSF  ='',I8,'' MVFZOF  ='',I8,'' MVFALBF ='',I8,
     &    '' MVFEMISF='',I8,'' MVFGETRL='',I8,'' MVFITM  ='',I8,/,
     &    '' MVFVEG  ='',I8,'' MVFVRLAN='',I8,'' MVFVRLDI='',I8,
     &    '' MVFZ0RLF='',I8,'' MVFALBSF='',I8,/,
     &    '' MVFCONT ='',I8,'' MVFSST  ='',I8,/,
     &    '' MVFSIG  ='',I8,'' MVFASQ  ='',I8,'' MVFLZ0H ='',I8)')
     &      MVARSF,MVFZ0F,MVFALBF,MVFEMISF,MVFGETRL,MVFITM,MVFVEG,
     &      MVFVRLAN,MVFVRLDI,MVFZ0RLF,MVFALBSF,MVFCONT, MVFSST,
     &      MVFSIG,MVFASQ,MVFLZ0H
        WRITE(I,'('' MVCLIP  ='',I8,'' MVPTPC  ='',I8,'' MVPWPC  ='',
     &            I8)')  MVCLIP,MVPTPC,MVPWPC
        WRITE(I,'('' MVCLIV  ='',I8,'' MVVIVEG ='',I8,'' MVVRSMIN='',I8,
     &          /,'' MVVARG  ='',I8,'' MVVSAB  ='',I8,'' MVVD2   ='',I8,
     &          /,'' MVVLAI  ='',I8,'' MVVHV   ='',I8,'' MVVZ0H  ='',I8)
     &          ')
     &      MVCLIV,MVVIVEG,MVVRSMIN,MVVARG,MVVSAB,MVVD2,MVVLAI,MVVHV,
     &      MVVZ0H
        WRITE(I,'('' MVCLIN  ='',I8,'' MVNTOP  ='',I8,'' MVNBAS  ='',I8,
     &            '' MVNACPR ='',I8,'' MVNNEBH ='',I8)')
     &      MVCLIN,MVNTOP,MVNBAS,MVNACPR,MVNNEBH
        WRITE(I,'('' MVCLIA  ='',I8,'' MVAESEA ='',I8,'' MVAELAN ='',I8,
     &            '' MVAEURB ='',I8,'' MVAEDES ='',I8)')
     &      MVCLIA,MVAESEA,MVAELAN,MVAEURB,MVAEDES
        WRITE(I,'('' MVCLIG  ='',I8,'' MVGICFR ='',I8,'' MVGSOUP ='',I8,
     &            '' MVGIRUP ='',I8,'' MVGCHSS ='',I8,/,'' MVGEVAP ='',
     &            I8,'' MVGTAUX ='',I8,'' MVGTAUY ='',I8)')
     &      MVCLIG,MVGICFR,MVGSOUP,MVGIRUP,MVGCHSS,MVGEVAP,MVGTAUX,
     &      MVGTAUY
        WRITE(I,'('' MVRADF  ='',I8,'' MVREMTD ='',I8,'' MVREMTU ='',I8,
     &            '' MVRTRSW ='',I8,/,'' MVRCLFR ='',I8,
     &            '' MVRCLLW ='',I8,'' MVRCLIW ='',I8)')
     &      MVRADF,MVREMTD,MVREMTU,MVRTRSW,MVRCLFR,MVRCLLW,MVRCLIW
        WRITE(I,'('' MVDIAG  ='',I8)')  MVDIAG 
        WRITE(I,'('' MVCLIX  ='',I8,'' MVXTSC  ='',I8,
     &    '' MVXSNO  ='',I8,'' MVXPWS  ='',I8,''  MVXPWP ='',I8,/,
     &    '' MVXORO  ='',I8,'' MVXTPC  ='',I8,''  MVXWPC ='',I8,/,
     &    '' MVXSAB  ='',I8,'' MVXD2   ='',I8)')
     &      MVCLIX,MVXTSC,MVXSNO,MVXPWS,MVXPWP,MVXORO,MVXTPC,MVXWPC,
     &      MVXSAB,MVXD2
      ENDIF

!     ------------------------------------------------------------------
!*      4.  CONTROL INITIALIZATIONS OF POINTERS FOR POST-PROCESSING
!           -------------------------------------------------------

      CALL FPINIPHY(INDEF)

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUGPPRP
