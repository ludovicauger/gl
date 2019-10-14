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
!	 entre 2008 et 2010 : L. Descamps - mélange des vecteurs singuliers par
!				     gaussian sampling + amplification des
!				     pertubations dépendant de la zone de calcul
!        Juillet 2011 : C. labadie - introduction de tableaux permettant
!	    			     de gérer un nombre de vecteurs singuliers
!				     variable
!        Juillet 2011 : A. Doerenbecher - ajout d'un switch permettant de
!                                    mélanger les vecteurs en mode sampling ou en 
!                                    mode "coefficients passés en namelist"
!        July 2013 : P. Cébron - implementation of coding standards
!                                  and optimization/OpenMP
!  ------------------------------------------------------------------
! Comments added by A. Doerenbecher
!  ------------------------------------------------------------------
! NCOF    : Configuration number
!           1: First call, just mix the vectors according to gaussian sampling or namelist coefficients
!           2: Second call, re-evaluate the mixing coefficient with respect to geographical doamins
!           3: not used
! NBVAR  : Max number of parameters
! NVAR    : number of parameters
! LVERB   : T = mode bavard
! NBVECT  : Number of vectors (input)
! NBPERT  : Number of perturbations (output)
! NECH    : Range (number) of the input vectors (0: initial or 24: final)
! (no more used : ZBAS    : "work" array (1 dimension) containing a single article of the "base" file)
! ZPER    : "work" array (1 dimension) containing a single article of the "vector" file
! ZOUT    : Array (4 dimensions) containing the whole output fieldset (perturbation)
! ZMUL    : Array containing the factor applied to the vectors to build the perturbations
!           dim1: Number of vectors, dim2: Number of perturbations
! RCO     : Regional coefficients, formerly :
! * REU     : Regional coefficient valid for EUrope
! * RHN     : Regional coefficient valid for Northern Hemisphere (without Europe)
! * RTR     : Regional coefficient valid for TRopics
! * RHS     : Regional coefficient valid for South Hemisphere
! * RCEU    : Regional coefficient valid for EUrope (from namelist)
! * RCHN    : Regional coefficient valid for Northern Hemisphere (without Europe) (from namelist)
! * RCTR    : Regional coefficient valid for TRopics (from namelist)
! * RCHS    : Regional coefficient valid for South Hemisphere (from namelist)
! * RLHN    : Regional coefficient valid for Northern Hemisphere (without Europe) (max threshold)
! * RLTR    : Regional coefficient valid for TRopics (max threshold)
! * RLHS    : Regional coefficient valid for South Hemisphere (max threshold)
! RMULT : idem after summer inflation
! NLEVMAX : Array with number of the top    level for each of the NBVAR variables (default is 1)
! NBLEV   : Array with number of the bottom level for each of the NBVAR variables (default is 1)
! NBLEVL  : Array with number of the bottom level for each of the NBVAR variables (default is 1)
!	    NOT USED IN THAT ROUTINE 
! LGSPERT : Use Gaussian Sampling (!!! Default value is TRUE) (max threshold)
! RMULF   : Array containing the factor applied to the vectors to build the perturbations
!           when LGSPERT = FALSE
! NULBAS  : Number of the logical unit for "base" file.
! NULNAM  : Number of the logical unit for the namelist (4)
!  ------------------------------------------------------------------
!
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMRIP0,  ONLY : NINDAT, NSSSSS
USE YOMLUN,   ONLY : NULOUT, NULERR
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE RANDOM_NUMBERS_MIX
!
!  ------------------------------------------------------------------
!


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)                   :: NCOF
! ----------------------------
INTEGER(KIND=JPIM),PARAMETER                    :: NBVAR=5_JPIM,JPNZON=15_JPIM,JPVECT=150_JPIM,JPPERT=150_JPIM
INTEGER(KIND=JPIM),PARAMETER                    :: ISHOUR=3600_JPIM ! seconds in one hour
INTEGER(KIND=JPIM),PARAMETER                    :: ISDAY=86400_JPIM ! seconds in one day
CHARACTER (LEN=*),PARAMETER                     :: CADRE1='CADRE1.OUT      ',CADRE2='CADRE2.OUT      ' ! FA cadres
LOGICAL,PARAMETER                               :: LMODERN=.FALSE. ! FALSE : old order for gaussian sampling
LOGICAL,PARAMETER                               :: LSPEC=.TRUE. ! TRUE, spectral fields only (FACILE, FAIENC).
LOGICAL,PARAMETER                               :: LFATAL=.TRUE. ! TRUE any error aborts the programme (FAITOU)
LOGICAL,PARAMETER                               :: LDNOMM=.TRUE. !TRUE, association des unite logiques a des noms de fichier(FAITOU)
LOGICAL                                         :: LDIMST=.FALSE. ! TRUE, impression de Statistiques de fichiers
LOGICAL                                         :: LINFLTOT=.FALSE.
LOGICAL			                              	    :: LMIRROR=.TRUE. ! false: simplex perturbations
INTEGER(KIND=JPIM)                              :: NBLEV(NBVAR)    ! Array containing (for each param) the bottom level
INTEGER(KIND=JPIM)                              :: NBLEVL(NBVAR)   ! Array containing (for each param) the bottom level - not used
INTEGER(KIND=JPIM)                              :: NLEVMAX(NBVAR)  ! Array containing (for each param) the top level 
!INTEGER(KIND=JPIM)                              :: NVARU ! number of variables without surfpressure
INTEGER(KIND=JPIM),PARAMETER                    :: NVAR=5_JPIM ! number of variables
INTEGER(KIND=JPIM)                              :: NBVECT,NBPERT,NECH,NBZONE ! from namelists
INTEGER(KIND=JPIM)                              :: IDATEF(11_JPIM) ! date of files
INTEGER(KIND=JPIM)                              :: JPER,JLEV,JVAR,JVEC,JZON ! loops
INTEGER(KIND=JPIM)                              :: IREP ! Return code for LFI routines
INTEGER(KIND=JPIM)                              :: INBARI ! Return code for LFI routines
INTEGER(KIND=JPIM)                              :: IPOS ! Next article position in LFI routines
INTEGER(KIND=JPIM)                              :: IPER ! Size of the articles in PERT
INTEGER(KIND=JPIM)                              :: IBAS ! Size of the articles in BASE
INTEGER(KIND=JPIM)                              :: KSMAX  ! spectral truncation
INTEGER(KIND=JPIM)                              :: ISEFRE ! number of spectral coefficients (dimension of ZPER)
INTEGER(KIND=JPIM)                              :: GRAINE ! gaussian sampling
INTEGER(KIND=JPIM)                              :: NVSZONE(JPNZON),KZONSTART(JPNZON),KZONEND(JPNZON) ! zones
INTEGER(KIND=JPIM)                              :: NULNAM,NULBAS,NUMFIC ! file numbers
INTEGER(KIND=JPIM)                              :: NSIZEPACK ! number of level packets and size of one for OpenMP
INTEGER(KIND=JPIM)                              :: INGRIB, INPDG, INBCSP, ISTRON, IPUILA, IDMOPL, NGRIB
! ----------------------------
REAL(KIND=JPRB)                                 :: RCOEFVS,RCOEFTMP
REAL(KIND=JPRB)                                 :: RMULF(JPVECT,JPPERT)
REAL(KIND=JPRB)                                 :: RC(JPNZON),RL(JPNZON)
REAL(KIND=JPRB),ALLOCATABLE                     :: ZMUL(:,:),RCO(:),RMULT(:),HAZ(:),ZOUT(:,:,:,:),POUT(:,:)
REAL(KIND=JPRB),ALLOCATABLE                     :: ZPER(:,:,:,:),PPER(:,:)
REAL(KIND=JPRB)                                 :: ZHOOK_HANDLE ! doctor Hook
REAL(KIND=JPRB)                                 :: RGRADINFL=0._JPRB
! ----------------------------
CHARACTER (LEN=12_JPIM)                         :: CNOMZONE(JPNZON)
CHARACTER (LEN=*),DIMENSION(NBVAR),PARAMETER    :: CVAR=(/'PRESSION    '&
                                                        &,'FONC.COURANT'&
							&,'HUMI.SPECIFI'&
                                                        &,'POT.VITESSE '&
							&,'TEMPERATURE '/)
CHARACTER(LEN=4_JPIM),ALLOCATABLE               :: CPREF(:)
CHARACTER                                       :: CFI*16,CNUM*3,CNAME*20,CECH*4
! ----------------------------
TYPE(randomNumberStream)                        :: ESP
! ----------------------------
LOGICAL                                         :: LVERB,LGSPERT
LOGICAL                                         :: LSETDIM ! TRUE, force the *FA* work dimensions with NAMDIM (WHAT FOR ?)
! ----------------------------
! declarations parametres FACIES et CHIEN
INTEGER(KIND=JPIM),ALLOCATABLE                  :: IINLOPA(:),IINOZPA(:)
INTEGER(KIND=JPIM)                              :: KQUAD,KULOUT,KINF,KHTYP,KDGEN,KDGSA
INTEGER(KIND=JPIM)                              :: IINIVER,IINLATI,IINXLON,IITRONC,IITYPTR
INTEGER(KIND=JPIM)                              :: IIMAXLEV,IIMAXGL,IIMAXLON,IIMAXTRUNC
REAL(KIND=JPRB),ALLOCATABLE                     :: ZZVALH(:),ZZVBH(:),ZZSINLA(:)
REAL(KIND=JPRB)                                 :: ZZCLOPO,ZZCODIL,ZEPS,ZZREF,ZZSLAPO,ZZSLOPO
REAL(KIND=JPRB)                                 :: PLOCEN
LOGICAL                                         :: LLLGARD,LDFICP
!
LOGICAL::LDUNF
REAL(KIND=JPRB)::PDUNF
! ----------------------------
#include "abor1.intfb.h"
#include "setran.intfb.h"
#include "facilo.h"
#include "faieno.h"
#include "facilo_mt.h"
#include "faieno_mt.h"
! ----------------------------
NAMELIST/NAMDIM/KSMAX,LSETDIM
NAMELIST/NAMENS/NBPERT,NBLEV,NBLEVL,NLEVMAX,NBVECT,LVERB,NSIZEPACK,LMIRROR,RGRADINFL,LINFLTOT
NAMELIST/NAMOPTI/NECH,NBZONE,CNOMZONE,NVSZONE,RC,RL,LGSPERT,RMULF
NAMELIST/NAMCOEFVS/RCOEFVS
!
IF (LHOOK) CALL DR_HOOK('COMBI_OPTI',0_JPIM,ZHOOK_HANDLE)
!
! ---------------------------- Comment
WRITE(NULOUT,'('' [COMBI_OPTI] --- START --- '')')
! ---------------------------- Initialize
! initializations
NVSZONE(:)=0_JPIM
NULBAS = 11_JPIM
NULNAM = 4_JPIM
LGSPERT = .TRUE.
NGRIB = 123_JPIM
!
! ---------------------------- Read namelists (depending on the conf number)
WRITE(NULOUT,'('' [COMBI_OPTI] NCOF  = '',I3)') NCOF
IF(NCOF>1_JPIM) THEN
  OPEN(NULNAM,FILE='N_namcombi')
ELSE
  OPEN(NULNAM,FILE='namcombi')
ENDIF
! ----
READ(NULNAM,NAMENS)
! ----
REWIND (NULNAM)
READ(NULNAM,NAMOPTI)
! ----
IF(NCOF>1_JPIM) THEN
  REWIND (NULNAM)
  READ(NULNAM,NAMCOEFVS)
ENDIF
! ----
REWIND (NULNAM)
READ(NULNAM,NAMDIM)
CLOSE (NULNAM)

<<<<<<< HEAD
!ISEFRE=(KSMAX+1_JPIM)*(KSMAX+1_JPIM)

=======
>>>>>>> mf-CY46T1_bf.02
IF (NBPERT <= 0_JPIM) THEN
  CALL ABOR1(' [COMBI_OPTI] /NAMENS/ NBPERT = 0. ABORT.')
ELSE IF (NBVECT <= 0_JPIM) THEN
  CALL ABOR1(' [COMBI_OPTI] /NAMENS/ NBVECT = 0. ABORT.')
ELSE IF (KSMAX <= 0_JPIM) THEN
  WRITE(NULERR,'('' [COMBI_OPTI] /NAMDIM/ KSMAX not given in namelist NAMDIM.'')')
  WRITE(NULERR,'('' [COMBI_OPTI] /NAMDIM/ KSMAX = Truncation of spectral fields.'')')
  CALL ABOR1(' [COMBI_OPTI] /NAMDIM/ KSMAX not given in namelist NAMDIM.')
ELSE IF(NBVECT/=SUM(NVSZONE)) THEN ! ---------------------------- Test sur le nb de vecteurs singuliers
  WRITE(NULERR,'('' [COMBI_OPTI] NBVECT '',I3,'' | NVSZONE '',I2,'' | LA SOMME '',I3)') &
&                NBVECT,NVSZONE,SUM(NVSZONE)
  CALL ABOR1(' [COMBI_OPTI] NUMBERS OF VS ZONES ARE DIFFERENT. ABORT.')
ELSE IF(NBZONE<7_JPIM) THEN
  CALL ABOR1(' [COMBI_OPTI] INADEQUATE NUMBER OF ZONES. ABORT.')
ELSE IF(NBVAR<NVAR) THEN
  CALL ABOR1(' [COMBI_OPTI] INADEQUATE NUMBER OF VARIABLES. ABORT.')
ENDIF

WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ NBPERT  = '',I3)') NBPERT
WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ NBVECT  = '',I3)') NBVECT
WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ LVERB   = '',L2)') LVERB
WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ NVAR    = '',I3)') NVAR
WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ JVAR |     VAR.NAME | NLEVMAX &
& | NBLEV	'')')
DO JVAR = 1_JPIM, NVAR
  WRITE(NULOUT,'('' [COMBI_OPTI] /NAMENS/ '',I4,'' | '',A12,'' |   '',I4,&
&              '' |  '',I4)') JVAR,CVAR(JVAR),NLEVMAX(JVAR),NBLEV(JVAR)
ENDDO
WRITE(NULOUT,'('' [COMBI_OPTI] /NAMOPTI/ LGSPERT  = '',L2)') LGSPERT
WRITE(NULOUT,'('' [COMBI_OPTI] /NAMDIM/ KSMAX   = '',I8)') KSMAX
WRITE(NULOUT,'('' [COMBI_OPTI] /NAMDIM/ LSETDIM = '',L2)') LSETDIM
<<<<<<< HEAD
!WRITE(NULOUT,'('' [COMBI_OPTI] ISEFRE = '',I8)') ISEFRE
=======
>>>>>>> mf-CY46T1_bf.02
WRITE(NULOUT,'('' [COMBI_OPTI] NOM DES ZONES DE VECTEURS SINGULIERS = '',A)') CNOMZONE(1:NBZONE)
WRITE(NULOUT,'('' [COMBI_OPTI] COEFF = '',F6.2)') RC(1:NBZONE)
WRITE(NULOUT,'('' [COMBI_OPTI] COEFF VS = '',F6.2)') RCOEFVS
WRITE(NULOUT,'('' [COMBI_OPTI] NBLEV = '',I3)') NBLEV
!
! ---------------------------- Set up des coefficients de zonage
!
IF(NCOF>1) THEN
  ALLOCATE(RCO(NBZONE))
  RCO(1)=RC(1)
  DO JZON=2,NBZONE
   RCO(JZON)=RC(JZON)*RCOEFVS
   IF (RCO(JZON)>RL(JZON)) THEN
      RCO(JZON)=RL(JZON)/RCOEFVS
   ELSE
      RCO(JZON)=RC(JZON)
   END IF
  END DO
  WRITE(NULOUT,'('' [COMBI_OPTI] FINAL COEFFS = '',F6.2)') RCO
ELSE
  WRITE(NULOUT,'('' [COMBI_OPTI] FIRST CALL, NO GEOGRAPHICAL COEFFICIENTS.'')')
ENDIF

ALLOCATE(ZMUL(NBPERT,NBVECT))

! ---------------------------- Consistency checks
IF (.NOT.LGSPERT) THEN
  WRITE(NULERR,'('' [COMBI_OPTI] Do not use the Gaussian Sampling.'')') 
  WRITE(NULERR,'('' [COMBI_OPTI]        use coefficients from namelist.'')') 
  IF (NBVECT>JPVECT) THEN
    WRITE(NULERR,'('' [COMBI_OPTI] JPVECT = '',I5)') JPVECT
    WRITE(NULERR,'('' [COMBI_OPTI] NBVECT = '',I5)') NBVECT
    WRITE(NULERR,'('' [COMBI_OPTI] NBVECT>JPVECT. ABORT.'')')
    CALL ABOR1(' NBVECT>JPVECT.')
  ELSE IF (NBPERT>JPPERT) THEN
    WRITE(NULERR,'('' [COMBI_OPTI] JPPERT = '',I5)') JPPERT
    WRITE(NULERR,'('' [COMBI_OPTI] NBPERT = '',I5)') NBPERT
    WRITE(NULERR,'('' [COMBI_OPTI] NBPERT>JPPERT. ABORT.'')')
    CALL ABOR1(' NBPERT>JPPERT.')
  ENDIF
  DO JVEC=1_JPIM, NBVECT
    DO JPER=1_JPIM, NBPERT
      ZMUL(JPER,JVEC) = RMULF(JVEC,JPER)
    ENDDO
  ENDDO 
ENDIF

WRITE(NULOUT,'('' [COMBI_OPTI] '')')
WRITE(NULOUT,'('' [COMBI_OPTI] ---- Starting files operations ----'')')
WRITE(NULOUT,'('' [COMBI_OPTI] '')')
!
! Enregistrement des parametres de CADRE1 sur NULBAS
!       0.    Get software limits
!              -------------------
!
CALL FAVORI(INGRIB, INPDG, INBCSP, ISTRON, IPUILA, IDMOPL)
CALL FAGIOT(NGRIB, INPDG, INBCSP, ISTRON, IPUILA, IDMOPL)
CALL FALIMU(IIMAXLEV,IIMAXTRUNC,IIMAXGL,IIMAXLON)
IF (IIMAXTRUNC < KSMAX) THEN
  CALL ABOR1(' [COMBI_OPTI] : MAX. TRUNCATION IN *FA* TOO SMALL !')
ENDIF
IF (LSETDIM) THEN
  CALL FARFLU(IIMAXLEV,KSMAX,IIMAXGL,IIMAXLON)
ENDIF
!
!     1.    OPEN BASE FILE
!
CNAME='ICLR_000'
WRITE(NULOUT,'('' [COMBI_OPTI] /FALIMU/ IIMAXGL  = '',I8)') IIMAXGL
WRITE(NULOUT,'('' [COMBI_OPTI] /FALIMU/ IIMAXLEV = '',I8)') IIMAXLEV
WRITE(NULOUT,'('' [COMBI_OPTI] /FALIMU/ IIMAXTRUNC = '',I8)') IIMAXTRUNC
WRITE(NULOUT,'('' [COMBI_OPTI] /FALIMU/ IIMAXLON = '',I8)') IIMAXLON
WRITE(NULOUT,'('' [COMBI_OPTI] Open  input base file: name = &
& '',A,'' / lun = '',I3,''.'')') TRIM(ADJUSTL(CNAME)), NULBAS
CALL FAITOU(IREP,NULBAS,LDNOMM,CNAME,'OLD',LFATAL,LDIMST,0,1,INBARI,CADRE1)
CALL FADIES(IREP,NULBAS,IDATEF)
CALL FATCHA (IREP, CADRE1, .TRUE., ISEFRE)
WRITE(NULOUT,'('' [COMBI_OPTI] MOIS '',I2)') IDATEF(2_JPIM)
WRITE(NULOUT,'('' [COMBI_OPTI] ISEFRE = '',I8)') ISEFRE

CALL FATCHA (IREP, CADRE1, .TRUE., ISEFRE)

IF (LVERB) THEN
  WRITE(NULOUT,'('' [COMBI_OPTI] Content of '',A)') TRIM(ADJUSTL(CNAME))
  CALL LFILAF(IREP,NULBAS,LDIMST)
ENDIF
!
!*       2.    Read file characteristics
!              -------------------------
!

!
!     3.     INITIALIZATION OF ZOUT
!
ALLOCATE(ZOUT(ISEFRE,2_JPIM:NVAR,NLEVMAX(2_JPIM):NBLEV(2_JPIM),NBPERT))
ALLOCATE(POUT(ISEFRE,NBPERT))
ALLOCATE(CPREF(NLEVMAX(2_JPIM):NBLEV(2_JPIM)))

<<<<<<< HEAD
CALL FACILO(IREP,NULBAS,'SURF',1_JPIM,CVAR(1_JPIM),POUT(:,1_JPIM),LSPEC,LDUNF,PDUNF)
=======
CALL FACILO(IREP,NULBAS,'SURF',1_JPIM,CVAR(1_JPIM),POUT(:,1_JPIM),LSPEC)
>>>>>>> mf-CY46T1_bf.02
! ----- Loop on the levels
DO JLEV=NLEVMAX(2_JPIM),NBLEV(2_JPIM)
  WRITE(CNUM,'(I3.3)') JLEV
  CPREF(JLEV)='S'//CNUM
! ----- Loop on the parameters (variables)
  DO JVAR=2_JPIM,NVAR
    IF (LVERB) THEN
      ! ----- Set article name (parameter*level_number)
      CFI=CPREF(JLEV)//TRIM(ADJUSTL(CVAR(JVAR)))
      WRITE(NULOUT,'('' [COMBI_OPTI] vector '',I3,'': process '',A)') JVEC,TRIM(ADJUSTL(CFI))
      CALL LFINFO(IREP,NULBAS,CFI,IBAS,IPOS)
      WRITE(NULOUT,'('' [COMBI_OPTI] Base article size = '',I8)') IBAS
    ENDIF
! ----- Load the "base" data only once but one article at a time in "work" array
!       Store in ZOUT
<<<<<<< HEAD
    CALL FACILO(IREP,NULBAS,CPREF(JLEV),JLEV,CVAR(JVAR),ZOUT(:,JVAR,JLEV,1_JPIM),LSPEC,LDUNF,PDUNF)
=======
    CALL FACILO(IREP,NULBAS,CPREF(JLEV),JLEV,CVAR(JVAR),ZOUT(:,JVAR,JLEV,1_JPIM),LSPEC)
>>>>>>> mf-CY46T1_bf.02
! ----- Close loops on levels & parameters
  END DO
END DO
CALL FACAGE(CADRE1,.TRUE.)
CALL FAIRME(IREP,NULBAS,'UNKNOWN')

!$OMP PARALLEL DO
DO JPER=2_JPIM,NBPERT
    POUT(:,JPER)=POUT(:,1_JPIM)
    ZOUT(:,:,:,JPER)=ZOUT(:,:,:,1_JPIM)
ENDDO
!$OMP END PARALLEL DO
!
!            4. CALCUL DE LA COMBINAISON
!
WRITE(CECH,FMT='(I4.4)') NECH

ALLOCATE(ZPER(ISEFRE,2_JPIM:NVAR,NLEVMAX(2_JPIM):NBLEV(2_JPIM),NBVECT))
ALLOCATE(PPER(ISEFRE,NBVECT))

!$OMP PARALLEL DO
DO JVEC=1_JPIM, NBVECT
  CALL ASSEMBLE_SV(JVEC)
END DO
!$OMP END PARALLEL DO

! Test pour gaussian sampling (LGSPERT = T)
IF (LGSPERT) THEN
  WRITE(NULOUT,'('' [COMBI_OPTI] Set Gaussian perturbation coefficients.'')')
  NSSSSS=IDATEF(7_JPIM)*ISHOUR+IDATEF(4_JPIM)*ISHOUR+IDATEF(5_JPIM)*60_JPIM
  NINDAT=IDATEF(1_JPIM)*10000_JPIM+IDATEF(2_JPIM)*100_JPIM+IDATEF(3_JPIM)

  GRAINE=0_JPIM
  CALL SETRAN(GRAINE,ESP)
  ALLOCATE(HAZ(NBVECT*NBPERT))
!  HAZ=0.0_JPRB
  CALL gaussian_distribution(HAZ,ESP)

  WHERE(HAZ>3.0_JPRB) HAZ=3.0_JPRB
  WHERE(HAZ<-3.0_JPRB) HAZ=-3.0_JPRB

  IF (LMODERN) THEN
    DO JVEC=1_JPIM,NBVECT
      DO JPER=1_JPIM,NBPERT
        ZMUL(JPER,JVEC)=HAZ(JPER+NBPERT*(JVEC-1_JPIM))
      END DO
    END DO
  ELSE
    DO JPER=1_JPIM,NBPERT
      DO JVEC=1_JPIM,NBVECT
        ZMUL(JPER,JVEC)=HAZ(JVEC+NBVECT*(JPER-1_JPIM))
      END DO
    END DO
  ENDIF
  DEALLOCATE(HAZ)
  WRITE(NULOUT,'('' [COMBI_OPTI] ZMUL = '',4F6.2)')&
  & ZMUL(1_JPIM,1_JPIM),ZMUL(1_JPIM,NBVECT),ZMUL(NBPERT,1_JPIM),ZMUL(NBPERT,NBVECT)
ENDIF

ALLOCATE(RMULT(1_JPIM:NBVECT))
IF(NCOF>1_JPIM) THEN
  ! ajout de tableaux pour permettre un nombre de vecteurs singuliers 
  ! variable par zone et un nombre de zones variables.
  ! initialisation des vecteurs KZONSTART et KZONEND en fonction de 
  ! NVSZONE (nb de vecteurs par zone)
  KZONSTART(1_JPIM) = 1_JPIM
  KZONEND(1_JPIM)   = KZONSTART(1_JPIM) + NVSZONE(1_JPIM) - 1_JPIM
  DO JZON = 2_JPIM, NBZONE
    KZONSTART(JZON) = KZONEND(JZON-1_JPIM) + 1_JPIM
    KZONEND(JZON)   = KZONSTART(JZON) + NVSZONE(JZON) - 1_JPIM
  ENDDO
  ! Boucle sur les vecteurs pour attribuer les coefficients d'inflation en fonction de la zone
  DO JZON=1_JPIM, NBZONE
    DO JVEC=KZONSTART(JZON),KZONEND(JZON)
      ! ajout d'un coeff pour les VS EURAT pour limiter la sur-dipersion
      ! et d'un autre pour avoir plus de dispersion l'ete (mois 6,7,8,9)
      IF ((IDATEF(2_JPIM)==6_JPIM).OR.(IDATEF(2_JPIM)==9_JPIM)) THEN
        RMULT(JVEC)=RCO(JZON)*1.05_JPRB
      ELSE IF ((IDATEF(2_JPIM)==7_JPIM).OR.(IDATEF(2_JPIM)==8_JPIM)) THEN
        RMULT(JVEC)=RCO(JZON)*1.1_JPRB
      ELSE
        RMULT(JVEC)=RCO(JZON)
      ENDIF
    ENDDO
  ENDDO
  DEALLOCATE(RCO)
ELSE
  RMULT=1_JPRB
ENDIF


!$OMP PARALLEL DO
! ----- Store one "perturbation" data (in ZOUT)
DO JPER=1_JPIM,NBPERT
  DO JVEC=1_JPIM, NBVECT
    RCOEFTMP=RMULT(JVEC)*ZMUL(JPER,JVEC)
    POUT(:,JPER)=POUT(:,JPER)+RCOEFTMP*PPER(:,JVEC)
    ZOUT(:,:,:,JPER)=ZOUT(:,:,:,JPER)+RCOEFTMP*ZPER(:,:,:,JVEC)
  END DO
! ----- Write a "perturbation" data
  CALL ASSEMBLE_WRITE(JPER)
END DO
!$OMP END PARALLEL DO

DEALLOCATE(ZMUL)
DEALLOCATE(RMULT)
DEALLOCATE(ZPER)
DEALLOCATE(PPER)

DEALLOCATE(ZOUT)
DEALLOCATE(POUT)
CALL FACTUM(CADRE1) ! CADRE1 is not necessary anymore
!
WRITE(NULOUT,'('' [COMBI_OPTI] FIN / END '')')
!
IF (LHOOK) CALL DR_HOOK('COMBI_OPTI',1_JPIM,ZHOOK_HANDLE)
!
CONTAINS

  SUBROUTINE ASSEMBLE_SV(KVEC)

    USE FA_MOD, ONLY : FA_COM, NEW_FA, FREE_FA
    USE LFIMOD, ONLY : NEW_LFI, FREE_LFI

    INTEGER,INTENT(IN) :: KVEC
    INTEGER :: INBARI,IREP,JPER,JVAR,JLEV,ITHREAD,IERR,IDATEF2(11_JPIM)
    CHARACTER :: CNAME*20,CVEC*3,CFI*16
    TYPE (FA_COM), POINTER             :: YLFA
    LOGICAL::LDUNFMT
    REAL(KIND=JPRB)::PDUNFMT

    ITHREAD=2_JPIM*KVEC+NULBAS
    ALLOCATE (YLFA)
    ALLOCATE (YLFA%LFI)
    CALL NEW_LFI (YLFA%LFI, IERR)
    CALL NEW_FA (YLFA, IERR, KPNXFA=1, KPNXCA=1)
<<<<<<< HEAD
=======
    CALL FAGIOT(NGRIB, INPDG, INBCSP, ISTRON, IPUILA, IDMOPL)
>>>>>>> mf-CY46T1_bf.02
    YLFA%LOPENMP = .FALSE.
    !
    ! ----- Set the "vector" logical units and file names and open them
    !
    WRITE(CVEC,FMT='(I3.3)') KVEC
    CNAME='SVARPE'//TRIM(ADJUSTL(CVEC))//'+'//TRIM(ADJUSTL(CECH))
    CALL FAITOU_MT(YLFA,IERR,ITHREAD,LDNOMM,CNAME,'OLD',LFATAL,LDIMST,0_JPIM,1_JPIM,INBARI,CADRE2)
    CALL FADIES_MT(YLFA,IERR,ITHREAD,IDATEF2)
    IF (SUM(IDATEF)/=SUM(IDATEF2)) CALL ABOR1(' [COMBI_OPTI] DATES ARE DIFFERENT. ABORT.')
    IF (LVERB) THEN
      WRITE(NULOUT,'('' [COMBI_OPTI] Open '',A,'' as LUN '',I3)') &
        &          TRIM(ADJUSTL(CNAME)), ITHREAD
      WRITE(NULOUT,'('' [COMBI_OPTI] Content of '',A)') TRIM(ADJUSTL(CNAME))
      CALL LFILAF_MT(YLFA%LFI,IERR,ITHREAD,.TRUE.)
    ENDIF
    !
    ! ----- Evaluation et comparaison des cadres (CADRE1 et CADRE2) avec tolerance ZEPS
    !
    IF (KVEC==1_JPIM) THEN
      ALLOCATE(IINLOPA(IIMAXGL))
      ALLOCATE(IINOZPA(IIMAXGL))
      ALLOCATE(ZZSINLA(IIMAXGL))
      ALLOCATE(ZZVALH(0_JPIM:IIMAXLEV))
      ALLOCATE(ZZVBH(0_JPIM:IIMAXLEV))
      CALL FACIES_MT(YLFA,CADRE2,IITYPTR,ZZSLAPO,ZZCLOPO,ZZSLOPO,ZZCODIL,&
        & IITRONC,IINLATI,IINXLON,IINLOPA,IINOZPA,ZZSINLA,IINIVER,ZZREF,&
        & ZZVALH,ZZVBH,LLLGARD)
      IF (KSMAX/=IITRONC) THEN
        CALL ABOR1(' [COMBI_OPTI] : DIFFERENT TRUNCATION IN NAMELIST AND FILE !')
      ENDIF

      ! variables for CHIEN
      KQUAD=1_JPIM ! 
      LDFICP=.FALSE. ! parametre change dans chien
      KULOUT=6_JPIM ! valeur par defaut en general
      KINF=0_JPIM ! cle pour le type de test
      KHTYP=2_JPIM ! grille reguliere du CEP
      ZEPS=EPSILON(1.0_JPRB)*10000.0_JPRB
      PLOCEN = SIGN(1.0_JPRB,ZZSLOPO)*ACOS(ZZCLOPO)
      KDGSA=1_JPIM
      KDGEN=IINLATI

      CALL CHIEN(CADRE1,IITYPTR,ZZSLAPO,PLOCEN,&
      &           ZZCODIL,IITRONC,IINLATI,IINXLON,IINLOPA,IINOZPA,ZZSINLA,&
      &           KHTYP,IINIVER,ZZREF,ZZVALH,ZZVBH,KQUAD,KINF,&
      &           KDGSA,KDGEN,ZEPS,LDFICP,KULOUT)
      DEALLOCATE(IINLOPA)
      DEALLOCATE(IINOZPA)
      DEALLOCATE(ZZSINLA)
      DEALLOCATE(ZZVALH)
      DEALLOCATE(ZZVBH)
    ENDIF
    !
<<<<<<< HEAD
    CALL FACILO_MT(YLFA,IERR,ITHREAD,'SURF',JLEV,CVAR(1_JPIM),PPER(:,KVEC),LSPEC,LDUNFMT,PDUNFMT)
=======
    CALL FACILO_MT(YLFA,IERR,ITHREAD,'SURF',JLEV,CVAR(1_JPIM),PPER(:,KVEC),LSPEC)
>>>>>>> mf-CY46T1_bf.02
    DO JLEV=NLEVMAX(2_JPIM),NBLEV(2_JPIM)  ! ----- Loop on the levels
      DO JVAR=2_JPIM,NVAR  ! ----- Loop on the parameters (variables)
        !
        ! ----- Read a single article of the "vector" data
        IF (LVERB)THEN
          ! ----- Set article name (parameter*level_number)
          CFI=CPREF(JLEV)//TRIM(ADJUSTL(CVAR(JVAR)))
          WRITE(NULOUT,'('' [COMBI_OPTI] vector '',I3,'': process '',A)') KVEC,TRIM(ADJUSTL(CFI))
          CALL LFINFO_MT(YLFA%LFI,IERR,ITHREAD,CFI,IPER,IPOS)
          WRITE(NULOUT,'('' [COMBI_OPTI] Pert article size = '',I8)') IPER
          DO JPER=1_JPIM,NBPERT
            WRITE(NULOUT,'('' [COMBI_OPTI] pert '',I3,&
              &   '' * vector '',I3,''.'')') JPER,KVEC
          ENDDO
        ENDIF
<<<<<<< HEAD
        CALL FACILO_MT(YLFA,IERR,ITHREAD,CPREF(JLEV),JLEV,CVAR(JVAR),ZPER(:,JVAR,JLEV,KVEC),LSPEC,LDUNFMT,PDUNFMT)
=======
        CALL FACILO_MT(YLFA,IERR,ITHREAD,CPREF(JLEV),JLEV,CVAR(JVAR),ZPER(:,JVAR,JLEV,KVEC),LSPEC)
>>>>>>> mf-CY46T1_bf.02
      END DO  ! ----- Close loops on levels...
    END DO  !...& parameters
    !
    ! ----- Close the "vector" units
    CALL FAIRME_MT(YLFA,IERR,ITHREAD,'UNKNOWN')

    CALL FREE_LFI (YLFA%LFI, IERR)
    CALL FREE_FA (YLFA, IERR)
    DEALLOCATE (YLFA%LFI)
    DEALLOCATE (YLFA)

  END SUBROUTINE ASSEMBLE_SV

  SUBROUTINE ASSEMBLE_WRITE(KPER)

    USE FA_MOD, ONLY : FA_COM, NEW_FA, FREE_FA
    USE LFIMOD, ONLY : NEW_LFI, FREE_LFI

    INTEGER,INTENT(IN) :: KPER
    INTEGER :: INBARI,IDATEF2(11_JPIM),JVAR,JLEV,IERR,ITHREAD
    CHARACTER :: CNAME*20, CPER*3
    TYPE (FA_COM), POINTER             :: YLFA
    LOGICAL::LDUNFMT
    REAL(KIND=JPRB)::PDUNFMT

    WRITE(CPER,FMT='(I3.3)') KPER
    CNAME='ICLR_'//TRIM(ADJUSTL(CPER))
    IF (LVERB) THEN
      WRITE(NULOUT,'('' [COMBI_OPTI] Open output pert file: name = &
        &'',A,'' / lun = '',I3,''.'')') TRIM(ADJUSTL(CNAME)), ITHREAD
    ENDIF

    ITHREAD=2_JPIM*KPER+NULBAS
    ALLOCATE (YLFA)
    ALLOCATE (YLFA%LFI)
    CALL NEW_LFI (YLFA%LFI, IERR)
    CALL NEW_FA (YLFA, IERR, KPNXFA=2, KPNXCA=2)
<<<<<<< HEAD
=======
    CALL FAGIOT(NGRIB, INPDG, INBCSP, ISTRON, IPUILA, IDMOPL)
>>>>>>> mf-CY46T1_bf.02
    YLFA%LOPENMP = .FALSE.

    CALL FAITOU_MT(YLFA,IERR,ITHREAD,LDNOMM,CNAME,'OLD',LFATAL,LDIMST,0,1,INBARI,CADRE1)
    CALL FADIES_MT(YLFA,IERR,ITHREAD,IDATEF2)
    IF (SUM(IDATEF)/=SUM(IDATEF2)) CALL ABOR1(' [COMBI_OPTI] DATES ARE DIFFERENT. ABORT.')

    IF (LVERB) WRITE(NULOUT,'('' [COMBI_OPTI] part of ZOUT '',F36.32)') ZOUT(1000:1010,5,22,KPER)

<<<<<<< HEAD
    CALL FAIENO_MT(YLFA,IERR,ITHREAD,'SURF',JLEV,CVAR(1_JPIM),POUT(:,KPER),LSPEC,LDUNFMT,PDUNFMT)
    DO JLEV=NLEVMAX(2_JPIM),NBLEV(2_JPIM)  ! ----- Loop on the levels
      DO JVAR=2_JPIM,NVAR  ! ----- Loop on the parameters (variables)
        IF (LVERB) WRITE(NULOUT,'('' [COMBI_OPTI] FAIENC on pert '',I2)') KPER
        CALL FAIENO_MT(YLFA,IERR,ITHREAD,CPREF(JLEV),JLEV,CVAR(JVAR),ZOUT(:,JVAR,JLEV,KPER),LSPEC,LDUNFMT,PDUNFMT)
=======
    CALL FAIENO_MT(YLFA,IERR,ITHREAD,'SURF',JLEV,CVAR(1_JPIM),POUT(:,KPER),LSPEC)
    DO JLEV=NLEVMAX(2_JPIM),NBLEV(2_JPIM)  ! ----- Loop on the levels
      DO JVAR=2_JPIM,NVAR  ! ----- Loop on the parameters (variables)
        IF (LVERB) WRITE(NULOUT,'('' [COMBI_OPTI] FAIENC on pert '',I2)') KPER
        CALL FAIENO_MT(YLFA,IERR,ITHREAD,CPREF(JLEV),JLEV,CVAR(JVAR),ZOUT(:,JVAR,JLEV,KPER),LSPEC)
>>>>>>> mf-CY46T1_bf.02
      ENDDO  ! ----- Close loops on levels...
    END DO  !...& parameters
    IF (LVERB) WRITE(NULOUT,'('' [COMBI_OPTI] FAIRME on pert '',I2)') KPER
    CALL FAIRME_MT(YLFA,IERR,ITHREAD,'UNKNOWN')

    CALL FREE_LFI (YLFA%LFI, IERR)
    CALL FREE_FA (YLFA, IERR)
    DEALLOCATE (YLFA%LFI)
    DEALLOCATE (YLFA)

  END SUBROUTINE ASSEMBLE_WRITE
END
