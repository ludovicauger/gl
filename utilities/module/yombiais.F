
!=======================================================================
!  Objet : definitions des commons de biaistovs.F
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!  Derniere mise a jour : 
!=======================================================================

      MODULE YOMBIAIS

!-----------------------------------------------------------------------
!  CD ARGPROG : comdeck des arguments du programmes
!-----------------------------------------------------------------------
      INTEGER NDATFIN, NBRESLU, NBEIG, NSURF, NBBAND, NLISBD 
      INTEGER NCCL(50),NCNU(50),NCMER(50),NCTER(50),NCICE(50)
      REAL VMIN8, VMAX8, V8TER, V8ICE, VBDIV
      INTEGER NBOFF
      LOGICAL LCSCAN, LUSCAN, LCCOEF, LFSCAN, LFCOEF

!-----------------------------------------------------------------------
!  CD DEFSAT : comdeck des parametres des satellites
!-----------------------------------------------------------------------
      INTEGER NTSAT(0:10)
      REAL VTMIN8(0:49), VTMAX8(0:49), VT8(2,3)

!-----------------------------------------------------------------------
!  CD XXXDATA : comdeck des parametres des donnees
!       REFDATA = definitions fixes  (biais_init)
!       LOCDATA = specifique au fichier de donnees (biais_lecdata)
!-----------------------------------------------------------------------
      INTEGER NBCANO, NBRESM, NBSCAN, NVERSION, NUMSAT, NINDSAT, NDATDEB
      INTEGER NBCANOA, NTNUMCANO(50), NBORSCAN

!-----------------------------------------------------------------------
!  CD CONST : comdeck des constantes
!-----------------------------------------------------------------------
      INTEGER NULOUT, NULNAM, NULTOVS, NULSCAN, NULARCH, NABSI
      INTEGER NULMASK
      REAL RABSI, PI

!-----------------------------------------------------------------------
! masque rs
!-----------------------------------------------------------------------
      INTEGER IMASK(360,181)

      END MODULE YOMBIAIS
