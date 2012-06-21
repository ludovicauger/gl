      SUBROUTINE SUPHYFL

!**** *SUPHYFL*  - Initialize common PHYFLGx controlling physics' logic.

!     Purpose.
!     --------
!           Initialize to zero PHYFLGx, the common that controls the
!           logic of the physics of the model.

!**   Interface.
!     ----------
!        *CALL* *SUPHYFL.

!        Explicit arguments :
!        --------------------
!        None.

!        Implicit arguments :
!        --------------------
!        COMMON PHYFLAG.
!        COMMON PHYFLGE.
!        COMMON PHYFLGM.

!     Method.
!     -------
!        Every element of the commons is set to zero by definition here.

!     Externals.
!     ----------
!        None.

!     Author.
!     -------
!        J.-F. Geleyn.

!     Modifications.
!     --------------
!        Original : 90-11-24
!        Ajout PHYFLGE and PHYFLGM : 15-06-91
!     ------------------------------------------------------------------

      USE PHYFLAG  , ONLY : NALPH    ,NCLCC    ,NCLCH    ,NCLCL    ,
     &            NCLCM    ,NCLCT    ,NCP      ,NCPS     ,NCVGPS   ,
     &            NCVGQ    ,NCVGT    ,NCVGU    ,NCVGV    ,NDELP    ,
     &            NDIFCQ   ,NDIFCS   ,NDIFTQ   ,NDIFTS   ,NDPHIT   ,
     &            NDPHIV   ,NFCHOZ   ,NFCLL    ,NFCLN    ,NFCQNG   ,
     &            NFCS     ,NFEVL    ,NFEVN    ,NFHPCL   ,NFHPCN   ,
     &            NFHPSL   ,NFHPSN   ,NFONTE   ,NFPLCL   ,NFPLCN   ,
     &            NFPLSL   ,NFPLSN   ,NFRMH    ,NFRSO    ,NFRTH    ,
     &            NLH      ,NLHL     ,NLHN     ,NLHS     ,NLNPR    ,
     &            NMU0     ,NNEB     ,NOZONE   ,NPHI     ,NPHIF    ,
     &            NPRS     ,NPRSF    ,NQ       ,NQCLS    ,NQICE    ,
     &            NQLI     ,NQS      ,NR       ,NRDELP   ,NRH      ,
     &            NRHCLS   ,NRS      ,NSTRCU   ,NSTRCV   ,NSTRDU   ,
     &            NSTRDV   ,NSTRMU   ,NSTRMV   ,NSTRTU   ,NSTRTV   ,
     &            NT       ,NTCLS    ,NU       ,NUCLS    ,NV       ,
     &            NVCLS    ,NVERVEL
      USE PHYFLGE  , ONLY : NEAERO   ,NEALBF   ,NEALBM   ,NEALPH   ,
     &            NEARPR   ,NECFE    ,NECFQ    ,NECFXM   ,NECFYM   ,
     &            NECPS    ,NECPW    ,NEDQST   ,NEEMIF   ,NEEMIM   ,
     &            NEFQNG   ,NEGEOH   ,NEGFXM   ,NEGFYM   ,NEGWDS   ,
     &            NEGZOF   ,NEGZOM   ,NEHFDC   ,NEHFSD   ,NEKBAS   ,
     &            NEKTOP   ,NELSMK   ,NELWFC   ,NELWFT   ,NEPRSH   ,
     &            NEQOZO   ,NEQSAT   ,NEQSSU   ,NEQWTH   ,NEROFD   ,
     &            NEROFS   ,NESDOR   ,NESEEN   ,NESEET   ,NESEEU   ,
     &            NESNCO   ,NESNMS   ,NESPS    ,NESPW    ,NESTAB   ,
     &            NESWFC   ,NESWFT   ,NETCLI   ,NETDPL   ,NETFE    ,
     &            NETFQ    ,NETFXM   ,NETFYM   ,NETSU    ,NETWTH   ,
     &            NEUMGC   ,NEVEET   ,NEVEEU   ,NEVEGC   ,NEVVEL   ,
     &            NEWCLI   ,NEWDPL   ,NEWFDC   ,NEWFSD   ,NEWSUR
      USE PHYFLGM  , ONLY : NAEDES   ,NAELAN   ,NAESEA   ,NAEURB   ,
     &            NALB     ,NALBF    ,NARG     ,NCD      ,NCDN     ,
     &            NCDROV   ,NCG      ,NCH      ,NCHROV   ,NCHV     ,
     &            NCN      ,NCT      ,NC1      ,NC2      ,NC3      ,
     &            NDQSTS   ,ND1      ,ND2      ,NEMIS    ,NEMISF   ,
     &            NFCHSP   ,NFEVV    ,NFLWSP   ,NFRSODS  ,NFRSOPS  ,
     &            NFTR     ,NGETRL   ,NGWDCS   ,NGZZ     ,NGZ0     ,
     &            NGZ0F    ,NGZ0H    ,NGZ0RLF  ,NHQ      ,NHTR     ,
     &            NHU      ,NHV      ,NITM     ,NIVEG    ,NKOZO    ,
     &            NKTROV   ,NKUROV   ,NLAI     ,NLSCPE   ,NNBVNO   ,
     &            NNBVNOB  ,NNEBH    ,NNEBS    ,NNEIJ    ,NNEIJG   ,
     &            NNEIJV   ,NNLAB    ,NNND     ,NQCO2    ,NQLIS    ,
     &            NQO3     ,NQSAT    ,NQSATS   ,NQW      ,NRHONS   ,
     &            NRSMIN   ,NRUISL   ,NRUISP   ,NRUISS   ,NSAB     ,
     &            NSGST    ,NSNS     ,NSTAB    ,NTP      ,NTS      ,
     &            NTW      ,NVEG0    ,NVEGS    ,NVRLAN   ,NVRLDI   ,
     &            NWFC     ,NWL      ,NWLMX    ,NWP      ,NWPMX    ,
     &            NWS      ,NWSEQ    ,NWSMX    ,NWWILT

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------


!     GENERAL INPUT/OUTPUT VALUES (PHYSICS-INDEPENDENT).

      NALPH=0
      NCLCC=0
      NCLCH=0
      NCLCL=0
      NCLCM=0
      NCLCT=0
      NCP=0
      NCPS=0
      NCVGPS=0
      NCVGQ=0
      NCVGT=0
      NCVGU=0
      NCVGV=0
      NDELP=0
      NDIFCQ=0
      NDIFCS=0
      NDIFTQ=0
      NDIFTS=0
      NDPHIT=0
      NDPHIV=0
      NFCHOZ=0
      NFCLL=0
      NFCLN=0
      NFCQNG=0
      NFCS=0
      NFEVL=0
      NFEVN=0
      NFHPCL=0
      NFHPCN=0
      NFHPSL=0
      NFHPSN=0
      NFONTE=0
      NFPLCL=0
      NFPLCN=0
      NFPLSL=0
      NFPLSN=0
      NFRMH=0
      NFRSO=0
      NFRTH=0
      NLH=0
      NLHL=0
      NLHN=0
      NLHS=0
      NLNPR=0
      NMU0=0
      NNEB=0
      NOZONE=0
      NPHI=0
      NPHIF=0
      NPRS=0
      NPRSF=0
      NQ=0
      NQCLS=0
      NQICE=0
      NQLI=0
      NQS=0
      NR=0
      NRDELP=0
      NRH=0
      NRHCLS=0
      NRS=0
      NSTRCU=0
      NSTRCV=0
      NSTRDU=0
      NSTRDV=0
      NSTRMU=0
      NSTRMV=0
      NSTRTU=0
      NSTRTV=0
      NT=0
      NTCLS=0
      NU=0
      NUCLS=0
      NV=0
      NVCLS=0
      NVERVEL=0

!     ------------------------------------------------------------------

!*       1.1   Set default values to DMN physics flags
!              ---------------------------------------


!     PHYSICS-DEPENDENT OUTPUT AND INTER-ROUTINE COMMUNICATION FOR THE
!     DMN PHYSICS PACKAGE.

      NAEDES=0
      NAELAN=0
      NAESEA=0
      NAEURB=0
      NALB=0
      NALBF=0
      NARG=0
      NCD=0
      NCDN=0
      NCDROV=0
      NCG=0
      NCH=0
      NCHROV=0
      NCHV=0
      NCN=0
      NCT=0
      NC1=0
      NC2=0
      NC3=0
      NDQSTS=0
      ND1=0
      ND2=0
      NEMIS=0
      NEMISF=0
      NFCHSP=0
      NFEVV=0
      NFLWSP=0
      NFRSODS=0
      NFRSOPS=0
      NFTR=0
      NGETRL=0
      NGWDCS=0
      NGZZ=0
      NGZ0=0
      NGZ0F=0
      NGZ0RLF=0
      NGZ0H=0
      NHQ=0
      NHTR=0
      NHU=0
      NHV=0
      NITM=0
      NIVEG=0
      NKOZO=0
      NKTROV=0
      NKUROV=0
      NLAI=0
      NLSCPE=0

!     REMARK : THE TWO FOLLOWING VARIABLES CORRESPOND TO THE SAME ARRAY
!     BUT WITH INITIALIZATION IN TWO DIFFERENT ROUTINES (ACCOEFK -OR
!     ACNEBR- AND ACHMT).

      NNBVNO=0
      NNBVNOB=0
      NNEBH=0
      NNEBS=0
      NNEIJ=0
      NNEIJG=0
      NNEIJV=0
      NNLAB=0
      NNND=0
      NQCO2=0
      NQLIS=0
      NQO3=0
      NQSAT=0
      NQSATS=0
      NQW=0
      NRHONS=0
      NRSMIN=0
      NRUISL=0
      NRUISP=0
      NRUISS=0
      NSAB=0
      NSGST=0
      NSNS=0
      NSTAB=0
      NTP=0
      NTS=0
      NTW=0
      NVEG0=0

!     REMARK : THE FOLLOWING VARIABLE SHOULD HAVE BEEN NVEG (ARRAY PVEG)
!     BUT THIS WOULD HAVE CONFLICTED WITH ANOTHER SETUP.

      NVEGS=0
      NVRLAN=0
      NVRLDI=0
      NWFC=0
      NWL=0
      NWLMX=0
      NWP=0
      NWPMX=0
      NWS=0
      NWSEQ=0
      NWSMX=0
      NWWILT=0


!     ------------------------------------------------------------------

!*       1.2   Set default values to ECMWF physics flags
!              -----------------------------------------


!     PHYSICS-DEPENDENT OUTPUT AND INTER-ROUTINE COMMUNICATION FOR THE
!     ECMWF PHYSICS PACKAGE.

      NEAERO=0
      NEALBF=0
      NEALBM=0
      NEALPH=0
      NEARPR=0
      NECFE =0
      NECFQ =0
      NECFXM=0
      NECFYM=0
      NECPS =0
      NECPW =0
      NEDQST=0
      NEEMIF=0
      NEEMIM=0
      NEFQNG=0
      NEGEOH=0
      NEGFXM=0
      NEGFYM=0
      NEGWDS=0
      NEGZOF=0
      NEGZOM=0
      NEHFDC=0
      NEHFSD=0
      NEKBAS=0
      NEKTOP=0
      NELSMK=0
      NELWFC=0
      NELWFT=0
      NEPRSH=0
      NEQOZO=0
      NEQSAT=0
      NEQSSU=0
      NEQWTH=0
      NEROFD=0
      NEROFS=0
      NESDOR=0
      NESEEN=0
      NESEET=0
      NESEEU=0
      NESNCO=0
      NESNMS=0
      NESPS =0
      NESPW =0
      NESTAB=0
      NESWFC=0
      NESWFT=0
      NETCLI=0
      NETDPL=0
      NETFE =0
      NETFQ =0
      NETFXM=0
      NETFYM=0
      NETSU =0
      NETWTH=0
      NEUMGC=0
      NEVEET=0
      NEVEEU=0
      NEVEGC=0
      NEVVEL=0
      NEWCLI=0
      NEWDPL=0
      NEWFDC=0
      NEWFSD=0
      NEWSUR=0

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPHYFL
