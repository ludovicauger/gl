
!=======================================================================
!  Objet : definitions de la namelist de biaistovs.f
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!  Modifications
!    14/10/98 : passage canal 10 a 8
!=======================================================================

!-----------------------------------------------------------------------
!  NA NAARG : NAMELIST NAARG, contenant les arguments pour le 
!              programme biaistovs.f
!
!    NDATFIN :  X :  date finale (yyyymmddhh)  
!    NBRESLU : 80 :  nb de reseaux  
!    VMIN8   : -6 :  borne mini pour le QC canal 8 sur mer
!    VMAX8   :  8 :  borne maxi pour le QC canal 8 sur mer
!    V8TER   : -2 :  offset borne mini QC canal 8 sur terre
!    V8ICE   : -4 :  offset borne mini QC canal 8 sur glace
!    NBEIG   : NBPRED :  nb de vecteurs propres utilises
!    LCSCAN  :  T :  calcul des biais angulaires
!    LUSCAN  :  T :  utilisation des biais angulaires
!    LCCOEF  :  T :  calcul des coefficients
!    LFSCAN  :  T :  archivage des coefficients angulaires
!    LFCOEF  :  T :  archivage des coefficients
!    NSURF   :  2 :  surface de calcul  1=mer,2=terre/mer,3=terre
!    NBAND   : 18 :  nb de bandes de latitudes  - scan
!    NLISBD  :  2 :  nb de bandes pour lissage - scan
!    NCCL    : 1-8,10-15,22-26,32-41 :  canaux utilises ciel clair
!    NCNU    : 1-3,22-26,31-41       :  canaux utilises ciel nuageux
!    NCMER   : 1-8,10-15,22-26,32-41 :  canaux utilises sur mer
!    NCTER   : 1-6,11,12,23-26,32-41 :  canaux utilises sur terre
!    NCICE   : 1-6,23-27,32-41       :  canaux utilises sur glace de mer
!        tableaux de 47 - 1=utilise sinon 0
!
!-----------------------------------------------------------------------

      NAMELIST / NAARG / NDATFIN, NBRESLU,  
     &                   VMIN8, VMAX8, V8TER, V8ICE, NBEIG,
     &                   LCSCAN, LUSCAN, LCCOEF, LFSCAN, LFCOEF, 
     &                   NSURF, NBBAND, NLISBD, NCCL, NCMER, NCNU, 
     &                   NCTER, NCICE


