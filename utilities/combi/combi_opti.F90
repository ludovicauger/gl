      SUBROUTINE COMBI_OPTI(NCOF)
!
!**** *COMBI_OPTI*   COMBI tool
!
!     Purpose.
!     --------
!          This subroutine combines the singular vectors
!          according the coefficient PCOEF in the PEACE framework.
!
!**   Interface.
!     ----------
!        *CALL* *COMBI_OPTI(..)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          PCOEFF : coefficient to be used in the SVs combination.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        PEACE documentation.
!
!     Author.
!     -------
!        J. NICOLAU (METEO FRANCE/DPREVI/COMPAS/P)

!     Modifications.
!     --------------
!        Original : DECEMBER 2004.
!        Janvier 2007 : C. Labadie - redefinition des types selon ARPEGE
!                                    passage en implicit none
!                                    rajout de l'appel a ABOR1
!        entre 2008 et 2010 : L. Descamps - mélange des vecteurs singuliers par
!                                    gaussian sampling + amplification des
!                                    pertubations dépendant de la zone de calcul
!        Juillet 2011 : C. labadie - introduction de tableaux permettant
!                                    de gérer un nombre de vecteurs singuliers
!                                    variable
!        Juillet 2011 : A. Doerenbecher - ajout d'un switch permettant de
!                                    mélanger les vecteurs en mode sampling ou en
!                                    mode "coefficients passés en namelist"
!  ------------------------------------------------------------------
! Comments added by A. Doerenbecher
!  ------------------------------------------------------------------
! NCOF    : Configuration number
!           1: First call, just mix the vectors according to gaussian sampling or namelist coefficients
!           2: Second call, re-evaluate the mixing coefficient with respect to geographical doamins
!           3:
! JPNVAR  : Max number of parameters
! NVAR    : number of parameters
! LVERB   : T = mode bavard
! NBVECT  : Number of vectors (input)
! NBPERT  : Number of perturbations (output)
! NECH    : Range (number) of the input vectors (0: initial or 24: final)
! ZBAS    : "work" array (1 dimension) containing a single article of the "base" file
! ZPER    : "work" array (1 dimension) containing a single article of the "vector" file
! ZOUT    : Array (4 dimensions) containing the whole output fieldset (perturbation)
! ZMUL    : Array containing the factor applied to the vectors to build the perturbations
!           dim1: Number of vectors, dim2: Number of perturbations
! REU     : Regional coefficient valid for EUrope
! RHN     : Regional coefficient valid for Northern Hemisphere (without Europe)
! RTR     : Regional coefficient valid for TRopics
! RHS     : Regional coefficient valid for South Hemisphere
! RCEU    : Regional coefficient valid for EUrope (from namelist)
! RCHN    : Regional coefficient valid for Northern Hemisphere (without Europe) (from namelist)
! RCTR    : Regional coefficient valid for TRopics (from namelist)
! RCHS    : Regional coefficient valid for South Hemisphere (from namelist)
! RLHN    : Regional coefficient valid for Northern Hemisphere (without Europe) (max threshold)
! RLTR    : Regional coefficient valid for TRopics (max threshold)
! RLHS    : Regional coefficient valid for South Hemisphere (max threshold)
! NLEVMAX : Array with number of the top    level for each of the JPNVAR variables (default is 1)
! NBLEV   : Array with number of the bottom level for each of the JPNVAR variables (default is 1)
! NBLEVL  : Array with number of the bottom level for each of the JPNVAR variables (default is 1)
!           NOT USED IN THAT ROUTINE
! LGSPERT : Use Gaussian Sampling (!!! Default value is TRUE) (max threshold)
! RMULF   : Array containing the factor applied to the vectors to build the perturbations
!           when LGSPERT = FALSE
! NULBAS  : Number of the logical unit for "base" file.
! NULNAM  : Number of the logical unit for the namelist (4)
!  ------------------------------------------------------------------
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMRIP  ,ONLY :NINDAT  ,NSSSSS
USE RANDOM_NUMBERS_MIX
USE YOMLUN, ONLY    : NULOUT, NULERR
!
!  ------------------------------------------------------------------
!
IMPLICIT NONE
! ----------------------------
INTEGER(KIND=JPIM),PARAMETER                    :: JPNVAR=5,JPNZON=15
INTEGER(KIND=JPIM),PARAMETER                    :: JPVECT=150
INTEGER(KIND=JPIM),PARAMETER                    :: JPPERT=150
INTEGER(KIND=JPIM),PARAMETER                    :: ISHOUR=3600 ! seconds in one hour
INTEGER(KIND=JPIM),PARAMETER                    :: ISDAY=86400 ! seconds in one day
CHARACTER (LEN=*),PARAMETER                     :: CADRE1='CADRE1.OUT      '
CHARACTER (LEN=*),PARAMETER                     :: CADRE2='CADRE2.OUT      '
CHARACTER (LEN=*),PARAMETER                     :: CADRE3='CADRE3.OUT      '
! ----------------------------
INTEGER(KIND=JPIM),INTENT(IN)                   :: NCOF
INTEGER(KIND=JPIM),DIMENSION(JPNVAR)            :: NBLEV    ! Array containing (for each param) the bottom level
INTEGER(KIND=JPIM),DIMENSION(JPNVAR)            :: NBLEVL   ! Array containing (for each param) the bottom level - not used
INTEGER(KIND=JPIM),DIMENSION(JPNVAR)            :: NLEVMAX  ! Array containing (for each param) the top level
INTEGER(KIND=JPIM), DIMENSION(:,:), ALLOCATABLE :: NUMFIC
INTEGER(KIND=JPIM)                              :: KLEVSIZE ! maximum number of levels to be written in ZOUT
INTEGER(KIND=JPIM)                              :: NVAR
INTEGER(KIND=JPIM)                              :: NULBAS,NULNAM
INTEGER(KIND=JPIM)                              :: NBVECT,NBPERT,NECH
INTEGER(KIND=JPIM)                              :: IDATEF(11), ILMO(12)
INTEGER(KIND=JPIM)                              :: JPER,JLEV,JVAR,JVEC,JZON
INTEGER(KIND=JPIM)                              :: IREP ! Return code for LFI routines
INTEGER(KIND=JPIM)                              :: IPOS ! Next article position in LFI routines
INTEGER(KIND=JPIM)                              :: IPER ! Size of the articles in PERT
INTEGER(KIND=JPIM)                              :: IBAS ! Size of the articles in BASE
INTEGER(KIND=JPIM)                              :: KSMAX  ! spectral truncation
INTEGER(KIND=JPIM)                              :: KSPEC2G ! number of spectral coefficients (dimension of ZBAS and ZPER)
INTEGER(KIND=JPIM)                              :: GRAINE,ISSSS,NUSSSS,INC,NUDATE
INTEGER(KIND=JPIM)                              :: NBZONE
INTEGER(KIND=JPIM),DIMENSION(JPNZON)            :: NVSZONE,KZONSTART,KZONEND
! ----------------------------
REAL(KIND=JPRB)                                 :: RMULT
REAL(KIND=JPRB)                                 :: RCOEFVS,Z_RINC
REAL(KIND=JPRB),DIMENSION(JPNZON)               :: RCO,RC,RL
REAL(KIND=JPRB),DIMENSION(JPVECT,JPPERT)        :: RMULF
REAL(KIND=JPRB),DIMENSION(:,:,:,:), ALLOCATABLE :: ZOUT
REAL(KIND=JPRB),DIMENSION(:,:), ALLOCATABLE     :: ZMUL
REAL(KIND=JPRB),DIMENSION(:), ALLOCATABLE       :: HAZ
REAL(KIND=JPRB),DIMENSION(:), ALLOCATABLE       :: ZPER
REAL(KIND=JPRB),DIMENSION(:), ALLOCATABLE       :: ZBAS
! ----------------------------
CHARACTER (LEN=12),DIMENSION(JPNZON)            :: CNOMZONE
CHARACTER (LEN=12),DIMENSION(JPNVAR)              :: CVAR=(/'PRESSION    '&
                                                        &,'FONC.COURANT'&
                                                        &,'POT.VITESSE '&
                                                        &,'HUMI.SPECIFI'&
                                                        &,'TEMPERATURE '/)
CHARACTER                                       :: CFI*16,CNOM*12,CNUM*3,CPREF*4,CNAME*20
CHARACTER (LEN=3)                               :: CVEC,CPER
CHARACTER (LEN=4)                               :: CECH
! ----------------------------
TYPE(randomNumberStream)                        :: ESP
! ----------------------------
LOGICAL                                         :: LVERB,LGSPERT
LOGICAL                                         :: LLOUT
LOGICAL                                         :: LFATAL  ! TRUE any error aborts the programme
LOGICAL                                         :: LSETDIM ! TRUE, force the *FA* work dimensions with NAMDIM
LOGICAL                                         :: LSPEC   ! TRUE, spectral fields only.
LOGICAL                                         :: LDNOMM  ! TRUE, association des unite logiques a des noms de fichier
LOGICAL                                         :: LDIMST  ! TRUE, impression de Statistiques a la fermeture
! ----------------------------
! declarations parametres FACIES et CHIEN
INTEGER(KIND=JPIM),ALLOCATABLE                  :: IINLOPA(:),IINOZPA(:)
INTEGER(KIND=JPIM)                              :: KQUAD,KULOUT,KINF,KHTYP,KDGEN,KDGSA
INTEGER(KIND=JPIM)                              :: IINIVER,IINLATI,IINXLON,IITRONC
INTEGER(KIND=JPIM)                              :: IITYPTR
INTEGER(KIND=JPIM)                              :: IIMAXLEV,IIMAXGL,IIMAXLON,IIMAXTRUNC
REAL(KIND=JPRB),ALLOCATABLE                     :: ZZVALH(:),ZZVBH(:)
REAL(KIND=JPRB),ALLOCATABLE                     :: ZZSINLA(:)
REAL(KIND=JPRB)                                 :: ZZCLOPO,ZZCODIL,ZEPS
REAL(KIND=JPRB)                                 :: ZZREF,ZZSLAPO,ZZSLOPO
REAL(KIND=JPRB)                                 :: PLOCEN
LOGICAL                                         :: LLLGARD
LOGICAL                                         :: LDFICP
!
! ----------------------------
!
! ----------------------------
#include "abor1.intfb.h"
#include "setran.intfb.h"
! ----------------------------
NAMELIST/NAMDIM/KSMAX,LSETDIM
NAMELIST/NAMENS/NBPERT,NBLEV,NBLEVL,NVAR,NLEVMAX,NBVECT,LVERB
NAMELIST/NAMOPTI/NECH,NBZONE,CNOMZONE,NVSZONE,RC,RL,LGSPERT,RMULF
NAMELIST/NAMCOEFVS/RCOEFVS
!
! ---------------------------- Comment
WRITE(NULOUT,'('' [COMBI_OPTI] --- START --- '')')
! ---------------------------- Initialize
! initialisation des vecteurs à une valeur nulle
RC(:)=0.0_JPRB
RCO(:)=0.0_JPRB
RL(:)=0.0_JPRB
NVSZONE(:)=0_JPIM
CNOMZONE(:)='-'
NULBAS = 10_JPIM
NULNAM = 4_JPIM
NLEVMAX(:) = 1_JPIM
NBLEV(:) = 1_JPIM
NBLEVL(:) = 1_JPIM
KSMAX = 0_JPIM
RMULF(:,:) = 0.0_JPRB
LVERB = .FALSE.
LFATAL = .TRUE.
LSPEC = .TRUE.
LDNOMM = .TRUE.
LDIMST = .TRUE.
LSETDIM = .FALSE.
LGSPERT = .TRUE.
NVAR = JPNVAR
!
! ---------------------------- Read namelists (depending on the conf number)
PRINT*,"CONTROL",NCOF
IF(NCOF>1) THEN
  OPEN(4,FILE='N_namcombi')
ELSE
  OPEN(4,FILE='namcombi')
ENDIF
print*,"surv1"
REWIND (NULNAM)
! ----
READ(NULNAM,NAMENS)
KLEVSIZE = 0
DO JVAR = 1, NVAR
  KLEVSIZE = MAX(KLEVSIZE,(NBLEV(JVAR)-NLEVMAX(JVAR)+1))
ENDDO

IF (KLEVSIZE == 0) THEN
  CALL ABOR1(' [COMBI_OPTI] /NAMENS/ KLEVSIZE = 0. ABORT.')
ENDIF
! ----
IF (LVERB) THEN
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ ----------------'')')
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ NBPERT  = '',I3)') NBPERT
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ NBVECT  = '',I3)') NBVECT
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ LVERB   = '',L2)') LVERB
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ NVAR    = '',I3)') NVAR
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ JVAR |     VAR.NAME | NLEVMAX &
&| NBLEV '')')
  DO JVAR = 1, NVAR
    WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ '',I4,'' | '',A12,'' |   '',I4,&
&''  |   '',I4)') JVAR,CVAR(JVAR),NLEVMAX(JVAR),NBLEV(JVAR)
  ENDDO
ENDIF
! ----
IF (NBPERT == 0_JPIM) THEN
  CALL ABOR1(' [COMBI_OPTI] /NAMENS/ NBPERT = 0. ABORT.')
ENDIF
IF (NBVECT == 0_JPIM) THEN
  CALL ABOR1(' [COMBI_OPTI] /NAMENS/ NBVECT = 0. ABORT.')
ENDIF
REWIND (NULNAM)
! ----
READ(NULNAM,NAMOPTI)
IF (LVERB) THEN
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMOPTI/ ----------------'')')
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMOPTI/ LGSPERT  = '',L2)') LGSPERT
ENDIF
print*,"surv2"
IF(NCOF>1) THEN
  REWIND (NULNAM)
  READ(NULNAM,NAMCOEFVS)
ENDIF
REWIND (NULNAM)
! ----
READ(NULNAM,NAMDIM)
IF (LVERB) THEN
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMDIM/ ----------------'')')
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMDIM/ KSMAX   = '',I8)') KSMAX
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMDIM/ LSETDIM = '',L2)') LSETDIM
ENDIF
IF (KSMAX == 0) THEN
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMDIM/ KSMAX not given in namelist NAMDIM.'')')
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMDIM/ KSMAX = Truncation of spectral fields.'')')
  CALL ABOR1(' [COMBI_OPTI] /NAMDIM/ KSMAX not given in namelist NAMDIM.')
ENDIF
KSPEC2G=(KSMAX+1)*(KSMAX+2)
IF (LVERB) THEN
  WRITE(NULOUT,'('' [COMBI_OPTI] KSPEC2G = '',I8)') KSPEC2G
ENDIF
CLOSE (NULNAM)
print*,"surv3"
!
! ---------------------------- Allocate arrays
!
WRITE(NULOUT,'('' [COMBI_OPTI] Allocate arrays.'')')
ALLOCATE(NUMFIC(2,0:NBVECT))
ALLOCATE(ZOUT(JPNVAR,KLEVSIZE,NBPERT,KSPEC2G))
ALLOCATE(ZBAS(KSPEC2G))
ALLOCATE(ZPER(KSPEC2G))
ALLOCATE(ZMUL(NBVECT,NBPERT))
IF (LGSPERT) ALLOCATE(HAZ(NBVECT*NBPERT))
print*,"surv4"
!
! ---------------------------- Initialize arrays
!
ZPER(:)=0.0_JPRB
ZBAS(:)=0.0_JPRB
ZOUT(:,:,:,:)=0.0_JPRB
ZMUL(:,:)=0.0_JPRB
IF (LGSPERT) HAZ(:)=0.0_JPRB
!
! ---------------------------- Set up des coefficients de zonage
!
print*,"NOM DES ZONES DE VECTEURS SINGULIERS ",CNOMZONE
print*,"COEFF",RC
print*,RCOEFVS,NCOF
! ---------------------------- Test sur le nb de vecteurs singuliers
IF(NBVECT/=SUM(NVSZONE)) THEN
print*,"NBVECT ",NBVECT," NVSZONE ",NVSZONE," LA SOMME ",SUM(NVSZONE)
CALL ABOR1('CA MARCHE PAS')
END IF

IF(NCOF>1) THEN
  RCO(1)=RC(1)
  DO JZON=2,NBZONE
   RCO(JZON)=RC(JZON)*RCOEFVS
   IF (RCO(JZON)>RL(JZON)) THEN
      RCO(JZON)=RL(JZON)/RCOEFVS
   ELSE
      RCO(JZON)=RC(JZON)
   END IF
  END DO
  PRINT*,"les coeffs finaux"
  print*,RCO
ELSE
  WRITE(NULERR,'('' [COMBI_OPTI] CALLED WITH NCOF=1, NO GEOGRAPHICAL COEFFICIENTS.'')')
 PRINT*,"1er APPEL, PAS DE COEFF"
! Cette partie doit disparaitre
! RHN=1.0_JPRB
! RTR=0.0_JPRB
! RHS=1.0_JPRB
  RCO(1)=1.0_JPRB
  RCO(2)=1.0_JPRB
  RCO(3)=0.0_JPRB
  RCO(4)=0.0_JPRB
  RCO(5)=0.0_JPRB
  RCO(6)=0.0_JPRB
  RCO(7)=1.0_JPRB
ENDIF
PRINT*,"NBLEV",NBLEV
PRINT*,"NBVECT",NBVECT
PRINT*,"NBPERT",NBPERT
PRINT*,"----------------------------------------"
PRINT*,"----------------------------------------"
! ---------------------------- Consistency checks
IF (.NOT.LGSPERT) THEN
  WRITE(NULERR,'('' [COMBI_OPTI] Do not use the Gaussian Sampling.'')')
  WRITE(NULERR,'('' [COMBI_OPTI]        use coefficients from namelist.'')')
  IF (NBVECT>JPVECT) THEN
    WRITE(NULERR,'('' [COMBI_OPTI] JPVECT = '',I5)') JPVECT
    WRITE(NULERR,'('' [COMBI_OPTI] NBVECT = '',I5)') NBVECT
    WRITE(NULERR,'('' [COMBI_OPTI] NBVECT>JPVECT. ABORT.'')')
    CALL ABOR1(' NBVECT>JPVECT.')
  ENDIF
  IF (NBPERT>JPPERT) THEN
    WRITE(NULERR,'('' [COMBI_OPTI] JPPERT = '',I5)') JPPERT
    WRITE(NULERR,'('' [COMBI_OPTI] NBPERT = '',I5)') NBPERT
    WRITE(NULERR,'('' [COMBI_OPTI] NBPERT>JPPERT. ABORT.'')')
    CALL ABOR1(' NBPERT>JPPERT.')
  ENDIF
  DO JPER=1, NBPERT
    DO JVEC=1, NBVECT
      ZMUL(JVEC,JPER) = RMULF(JVEC,JPER)
    ENDDO
  ENDDO
ENDIF
WRITE(NULERR,'('' [COMBI_OPTI] '')')
WRITE(NULERR,'('' [COMBI_OPTI] ----------------------------------------'')')
WRITE(NULERR,'('' [COMBI_OPTI] '')')
!
!     1.    OPEN FA FILES
!
WRITE(CECH,FMT='(I4.4)') NECH
!
DO JPER=0, NBPERT
  WRITE(CPER,FMT='(I3.3)') JPER
  CNAME='ICLR_'//TRIM(ADJUSTL(CPER))
!  print*,'cname=',cname
  NUMFIC(2,JPER)=NULBAS+JPER
  IF (LVERB.AND.(JPER == 0)) THEN
    WRITE(NULERR,'('' [COMBI_OPTI] Open  input base file: name = '',A,'' / lun = '',I3,''.'')') TRIM(ADJUSTL(CNAME)), NUMFIC(2,JPER)
  ELSEIF (LVERB) THEN
    WRITE(NULERR,'('' [COMBI_OPTI] Open output pert file: name = '',A,'' / lun = '',I3,''.'')') TRIM(ADJUSTL(CNAME)), NUMFIC(2,JPER)
  ELSE
    WRITE(NULERR,'('' [COMBI_OPTI] '',A)') TRIM(ADJUSTL(CNAME))
  ENDIF
  CALL FAITOU(IREP,NUMFIC(2,JPER),LDNOMM,CNAME,'OLD',LFATAL,LDIMST,0,1,1,CADRE1)
  CALL LFIMST(IREP,NUMFIC(2,JPER),LDIMST)
  CALL FADIES(IREP,NUMFIC(2,JPER),IDATEF)

  IF (JPER == 0) THEN
!
! Enregistrement des parametres de CADRE1 sur NULBAS
!       0.    Get software limits
!              -------------------
!
    IF (LSETDIM) THEN
      CALL FALIMU(IIMAXLEV,IIMAXTRUNC,IIMAXGL,IIMAXLON)
      CALL FARFLU(IIMAXLEV,     KSMAX,IIMAXGL,IIMAXLON)
    ENDIF
    CALL FALIMU(IIMAXLEV,IIMAXTRUNC,IIMAXGL,IIMAXLON)
    IF (IIMAXTRUNC < KSMAX) THEN
      CALL ABOR1(' [COMBI_OPTI] : MAX. TRUNCATION IN *FA* TOO SMALL !')
    ENDIF

    ALLOCATE(IINLOPA(IIMAXGL))
    ALLOCATE(IINOZPA(IIMAXGL))
    ALLOCATE(ZZSINLA(IIMAXGL))
    ALLOCATE(ZZVALH(0:IIMAXLEV))
    ALLOCATE(ZZVBH(0:IIMAXLEV))
    IF (LVERB) THEN
      WRITE(NULOUT,'('' [COMBI_OPTI] /FALIMU/ IIMAXGL  = '',I8)') IIMAXGL
      WRITE(NULOUT,'('' [COMBI_OPTI] /FALIMU/ IIMAXLEV = '',I8)') IIMAXLEV
      WRITE(NULOUT,'('' [COMBI_OPTI] /FALIMU/ IIMAXTRUNC = '',I8)') IIMAXTRUNC
      WRITE(NULOUT,'('' [COMBI_OPTI] /FALIMU/ IIMAXLON = '',I8)') IIMAXLON
      WRITE(NULERR,'('' [COMBI_OPTI] Content of '',A)') TRIM(ADJUSTL(CNAME))
      LLOUT=.TRUE.
      CALL LFILAF(IREP,NULBAS,LLOUT)
    ENDIF
  ENDIF

!*       1.    Read file characteristics
!              -------------------------
!
  CALL FACIES(CADRE1,IITYPTR,ZZSLAPO,ZZCLOPO,ZZSLOPO,ZZCODIL,&
   & IITRONC,IINLATI,IINXLON,IINLOPA,IINOZPA,ZZSINLA,IINIVER,ZZREF,&
   & ZZVALH,ZZVBH,LLLGARD)
ENDDO

! Test pour gaussian sampling (LGSPERT = T)

IF (LGSPERT) THEN
  IF (LVERB) THEN
    WRITE(NULERR,'('' [COMBI_OPTI] Set Gaussian perturbation coefficients.'')')
  ENDIF
  ISSSS=IDATEF(7)*ISHOUR+IDATEF(4)*ISHOUR+IDATEF(5)*60
  NUSSSS=MOD(ISSSS,ISDAY)

  Z_RINC=REAL(ISSSS,JPRB)/REAL(ISDAY,JPRB)
  INC=INT(Z_RINC)
  IF (INC /= 0) THEN
    CALL UPDCAL(IDATEF(3),IDATEF(2),IDATEF(1),INC,&
&   IDATEF(3),IDATEF(2),IDATEF(1),ILMO,20)
  ENDIF
  NUDATE=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)

  NINDAT=NUDATE
  NSSSSS=ISSSS

  GRAINE=0_JPIM
  CALL SETRAN(GRAINE,ESP)
  HAZ=0.0_JPRB
  CALL gaussian_distribution(HAZ,ESP)

  DO JPER=1,(NBVECT*NBPERT)
   IF(HAZ(JPER)>3.0) HAZ(JPER)=3.0_JPRB
   IF(HAZ(JPER)<-3.0) HAZ(JPER)=-3.0_JPRB
  END DO

  ZMUL=0.0_JPRB
  DO JPER=1,NBPERT
    DO JVEC=1,NBVECT
      ZMUL(JVEC,JPER)=HAZ(JVEC+(NBVECT*(JPER-1)))
    END DO
  END DO

  PRINT*,"HAZ2"
  DO JVEC=1,NBVECT
   PRINT*,ZMUL(JVEC,1),ZMUL(JVEC,5)
  END DO
  PRINT*,"--------------"
ENDIF
!
!
!            2. CALCUL DE LA COMBINAISON
!
! ajout d'un coeff pour les VS EURAT pour limiter la sur-dipersion
! et d'un autre pour avoir plus de dispersion l'ete (mois 6,7,8,9)
! ajout de tableaux pour permettre un nombre de vecteurs singuliers
! variable par zone et un nombre de zones variables.
RMULT=1.0_JPRB
! initialisation des vecteurs KZONSTART et KZONEND en fonction de
! NVSZONE (nb de vecteurs par zone)
KZONSTART(1) = 1
KZONEND(1)   = KZONSTART(1) + NVSZONE(1) - 1
DO JZON = 2, NBZONE
  KZONSTART(JZON) = KZONEND(JZON-1) + 1
  KZONEND(JZON)   = KZONSTART(JZON) + NVSZONE(JZON) - 1
ENDDO
! Boucle sur les vecteurs pour attribuer les coefficients d'inflation
! en fonction de la zone
DO JVEC=1, NBVECT
 IF(NCOF>1) THEN
 DO JZON=1, NBZONE
  IF ((JVEC >= KZONSTART(JZON)).AND.(JVEC <= KZONEND(JZON))) THEN
     RMULT=RCO(JZON)
  ENDIF
  PRINT*,"MOIS",IDATEF(2)
  IF ((IDATEF(2)==6).OR.(IDATEF(2)==9)) THEN
    RMULT=RMULT*1.05
  ENDIF
  IF ((IDATEF(2)==7).OR.(IDATEF(2)==8)) THEN
    RMULT=RMULT*1.1
  ENDIF
 END DO
 ENDIF
!
! ----- Set the "vector" logical units and file names and open them
!
 WRITE(CVEC,FMT='(I3.3)') JVEC
 CNAME='SVARPE'//TRIM(ADJUSTL(CVEC))//'+'//TRIM(ADJUSTL(CECH))
! print*,'cname=',cname
 NUMFIC(1,JVEC)=80_JPIM+JVEC
   IF (LVERB) THEN
    WRITE(NULERR,'('' [COMBI_OPTI] Open '',A,'' as LUN '',I3)') &
&                  TRIM(ADJUSTL(CNAME)), NUMFIC(1,JVEC)
  ENDIF
 CALL FAITOU(IREP,NUMFIC(1,JVEC),LDNOMM,CNAME,'OLD',LFATAL,LDIMST,0,1,1,CADRE2)
 CALL LFIMST(IREP,NUMFIC(1,JVEC),.FALSE.)
 CALL FADIES(IREP,NUMFIC(1,JVEC),IDATEF)
   IF ((JVEC == 1).AND.LVERB) THEN
    WRITE(NULERR,'('' [COMBI_OPTI] Content of '',A)') TRIM(ADJUSTL(CNAME))
    LLOUT=.TRUE.
    CALL LFILAF(IREP,NUMFIC(1,JVEC),LLOUT)
  ENDIF
!
! ----- Evaluation et comparaison des cadres (CADRE1 et CADRE2) avec tolerance ZEPS
!
   KQUAD=1 !
   LDFICP=.FALSE. ! parametre change dans chien
   KULOUT=6_JPIM ! valeur par defaut en general
   KINF=0_JPIM ! cle pour le type de test
   KHTYP=2_JPIM ! grille reguliere du CEP
   ZEPS=EPSILON(1.0_JPRB)*10000.0_JPRB
   PLOCEN = SIGN(1.0_JPRB,ZZSLOPO)*ACOS(ZZCLOPO)
   KDGSA=1_JPIM
   KDGEN=IINLATI
!
   CALL CHIEN(CADRE2,IITYPTR,ZZSLAPO,PLOCEN,&
   &           ZZCODIL,IITRONC,IINLATI,IINXLON,IINLOPA,IINOZPA,ZZSINLA,&
   &           KHTYP,IINIVER,ZZREF,ZZVALH,ZZVBH,KQUAD,KINF,&
   &           KDGSA,KDGEN,ZEPS,LDFICP,KULOUT)

!
! ----- Loop on the parameters (variables)
!
 DO JVAR=1,NVAR
  CNOM=CVAR(JVAR)
!
! ----- Loop on the levels
!
  DO JLEV=NLEVMAX(JVAR),NBLEV(JVAR)
!
! ----- Set article name (parameter*level_number)
!
    IF (JVAR==1) THEN
      CPREF='SURF'
    ELSE
      WRITE(CNUM,'(I3.3)') JLEV
      CPREF='S'//CNUM
    ENDIF
    CFI=CPREF//TRIM(ADJUSTL(CNOM))
    IF (LVERB) THEN
      WRITE(NULOUT,'('' [COMBI_OPTI] vector '',I3,'': process '',A)') JVEC,TRIM(ADJUSTL(CFI))
    ENDIF
!
! ----- Load the "base" data only once but one article at a time in "work" array
!       Store in ZOUT
!
    IF(JVEC==1) THEN
     CALL LFINFO(IREP,NULBAS,CFI,IBAS,IPOS)
     IF (LVERB) WRITE(NULOUT,'('' [COMBI_OPTI] Base article size = '',I8)') IBAS
     CALL FACILE(IREP,NULBAS,CPREF,JLEV,CNOM,ZBAS,LSPEC)
     DO JPER=1,NBPERT
        ZOUT(JVAR,JLEV,JPER,:)=ZBAS(:)
     ENDDO
    ENDIF
!
! ----- Read a single article of the "vector" data
!
    CALL LFINFO(IREP,NUMFIC(1,JVEC),CFI,IPER,IPOS)
    IF (LVERB) WRITE(NULOUT,'('' [COMBI_OPTI] Pert article size = '',I8)') IPER
    CALL FACILE(IREP,NUMFIC(1,JVEC),CPREF,JLEV,CNOM,ZPER,LSPEC)
!
! ----- Store a single article of the "perturbation" data (in ZOUT)
!
    DO JPER=1,NBPERT
      IF (LVERB) WRITE(NULOUT,'('' [COMBI_OPTI] pert '',I3,'' modified with '',&
&                E20.14,'' * vector '',I3,''.'')') JPER,(RMULT*ZMUL(JVEC,JPER)),JVEC
      ZOUT(JVAR,JLEV,JPER,:)=ZOUT(JVAR,JLEV,JPER,:)+ZPER(:)*(RMULT*ZMUL(JVEC,JPER))
    ENDDO
!
! ----- Empty "work" arrays
!
    ZPER=0.0_JPRB
    ZBAS=0.0_JPRB
!
! ----- Write a single article of the "perturbation" data (one perturbatio at a time)
!       but only when all the "vectors" have been read,
!       beacuse a perturbation may be a mix of several vectors.
!
    IF(JVEC==NBVECT) THEN
      DO JPER=1,NBPERT
        WRITE(NULOUT,'('' [COMBI_OPTI] FAIENC on pert '',I2)') JPER
        CALL FAIENC(IREP,NUMFIC(2,JPER),CPREF,JLEV,CNOM,ZOUT(JVAR,JLEV,JPER,:),LSPEC)
      ENDDO
    ENDIF
!
! ----- Close loops on levels & parameters
!
   END DO
  END DO
!
! ----- Close the "vector" units
!
  CALL FAIRME(IREP,NUMFIC(1,JVEC),'UNKNOWN')
  CLOSE(NUMFIC(1,JVEC))
END DO
!
!        3. FERMETURE DES FICHIERS
!
DO JPER=0, NBPERT
!!!! >>>>>>>>>>>>>>>>>>>>>>est ce que JPER=1 ?
  CALL FAIRME(IREP,NUMFIC(2,JPER),'UNKNOWN')
  CLOSE(NUMFIC(2,JPER))
ENDDO

!
WRITE(NULOUT,'('' [COMBI_OPTI] Deallocate arrays.'')')
!
!
!PRINT*,'DEALLOC'
!
DEALLOCATE(NUMFIC)
DEALLOCATE(ZOUT)
DEALLOCATE(ZBAS)
DEALLOCATE(ZPER)
DEALLOCATE(ZMUL)
IF (LGSPERT) DEALLOCATE(HAZ)
DEALLOCATE(IINLOPA)
DEALLOCATE(IINOZPA)
DEALLOCATE(ZZSINLA)
DEALLOCATE(ZZVALH)
DEALLOCATE(ZZVBH)
!
WRITE(NULOUT,'('' [COMBI_OPTI] FIN / END '')')
!
END
