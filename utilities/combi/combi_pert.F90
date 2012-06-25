SUBROUTINE COMBI_PERT(NARG)
!
!**** *COMBI_PERT*   COMBI tool
!
!     Purpose.
!     --------
!          This subroutine builds the perturbed initial states from 
!          the unperturbed analysis, the different perturbations and
!          low (SV) resolution analysis shifted to the high (forecast resolution)
!
!**   Interface.
!     ----------
!        *CALL* *COMBI_PERT

!        Explicit arguments :
!        --------------------
!        None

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
!        Octobre 2006 : C. Labadie - introduction de la routine CHIEN pour
!                                    ajouter une tolerance dans la 
!                                    comparaison des cadres
!        Janvier 2007 : C. Labadie - redefinition des types selon ARPEGE
!                                    passage en implicit none
!                                    rajout de l'appel a ABOR1
!        K. Yessad (Jan 2010): externalisation of group EGGX in XRD/IFSAUX
!  ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!  ------------------------------------------------------------------
IMPLICIT NONE
 INTEGER(KIND=JPIM),INTENT(IN)      :: NARG
 INTEGER(KIND=JPIM),PARAMETER       :: NMAX=300000,NVAR=5
 INTEGER(KIND=JPIM)                 :: NBPERT,NBVECT
 INTEGER(KIND=JPIM)                 :: JVAR,JLEV,INUM,IPERT
 INTEGER(KIND=JPIM)                 :: IDATEF(11)
 INTEGER(KIND=JPIM)                 :: NUMFIC
 INTEGER(KIND=JPIM),DIMENSION(NVAR) :: NBLEV,NBLEVL
 INTEGER(KIND=JPIM),DIMENSION(NVAR) :: IBAS,IPOS,IREP
 INTEGER(KIND=JPIM)                 :: IMOINS,IPLUS,ILENSP
 REAL(KIND=JPRB)                    :: ZPER(NMAX),ZBAS(NMAX)
 REAL(KIND=JPRB)                    :: ZOUT(NMAX),ZANA(NMAX)
 REAL(KIND=JPRB)                    :: ZBMP(NMAX),ZBMM(NMAX)
 REAL(KIND=JPRB)                    :: RCOEFVS,RCOEFBM
 CHARACTER (LEN=12),DIMENSION(NVAR) :: CVAR=(/'PRESSION    '&
                                            &,'FONC.COURANT'&
                                            &,'POT.VITESSE '&
                                            &,'HUMI.SPECIFI'&
                                            &,'TEMPERATURE '/)
 
 
 CHARACTER                           :: CFI*16,CNOM*12,CNUM*3
 CHARACTER                           :: CPREF*4,CNAME*20,CPER*3
 CHARACTER(LEN=*),PARAMETER          :: CADRE1='CADRE1.OUT      '
 CHARACTER(LEN=*),PARAMETER          :: CADRE2='CADRE2.OUT      '
 CHARACTER(LEN=*),PARAMETER          :: CADRE3='CADRE3.OUT      '
!
! --------------------------------------------------------------------
! declarations parametres FACIES et CHIEN
!
!
  INTEGER(KIND=JPIM),ALLOCATABLE    :: IINLOPA(:),IINOZPA(:)
  INTEGER(KIND=JPIM)                :: KQUAD,KULOUT,KINF,KHTYP,KDGEN,KDGSA
  INTEGER(KIND=JPIM)                :: IINIVER,IINLATI,IINXLON,IITRONC
  INTEGER(KIND=JPIM)                :: IITYPTR
  INTEGER(KIND=JPIM)                :: IIMAXLEV,IIMAXGL,IIMAXLON,IIMAXTRUNC 
  REAL(KIND=JPRB),ALLOCATABLE       :: ZZVALH(:),ZZVBH(:)
  REAL(KIND=JPRB),ALLOCATABLE       :: ZZSINLA(:)
  REAL(KIND=JPRB)                   :: ZZCLOPO,ZZCODIL,ZEPS
  REAL(KIND=JPRB)                   :: ZZREF,ZZSLAPO,ZZSLOPO
  REAL(KIND=JPRB)                   :: PLOCEN
  LOGICAL                           :: LLLGARD
  LOGICAL                           :: LDFICP
!
! --------------------------------------------------------------------

INTERFACE
#include "chien.h"
END INTERFACE

#include "abor1.intfb.h"

! --------------------------------------------------------------------
NAMELIST/NAMENS/NBPERT,NBVECT,NBLEV,NBLEVL
NAMELIST/NAMCOEFVS/RCOEFVS
NAMELIST/NAMCOEFBM/RCOEFBM
!
OPEN(4,FILE='namcombi')
IF(NARG/=2) THEN
  REWIND (4)
  READ(4,NAMCOEFBM)
ENDIF
IF(NARG<3) THEN
  REWIND (4)
  READ(4,NAMCOEFVS)
ENDIF
REWIND (4)
READ(4,NAMENS)
CLOSE (4)
PRINT*,"ENTRE COMBI_PERT"

IF(NARG<3) THEN
  PRINT*,"RCOEFF_VS",RCOEFVS
ELSE
  RCOEFVS=0.0_JPRB
ENDIF

IF(NARG/=2) THEN
  PRINT*,"RCOEFF_BM",RCOEFBM
  RCOEFBM=(RCOEFBM*0.5)
ELSE
  RCOEFBM=0.0_JPRB
ENDIF
!
!
!     1.    OUVERTURE DES FICHIERS FA
!

WRITE(CPER,FMT='(I3.3)') 0
IF(NARG<3) THEN
  CNAME='ICHR_'//TRIM(ADJUSTL(CPER))
ELSE
  CNAME='BMHR_'//TRIM(ADJUSTL(CPER))
ENDIF
print*,'cname=',cname
NUMFIC=20_JPIM
CALL FAITOU(IREP,NUMFIC,.TRUE.,CNAME,'OLD',.TRUE.,&
&              .TRUE.,2,1,1,CADRE1)
CALL LFIMST(IREP,NUMFIC,.FALSE.)
CALL FADIES(IREP,NUMFIC,IDATEF)
! VERIFICATION MEMOIRE
!
CALL LFINFO(IREP,20,'SURFPRESSION',ILENSP,IPOS)
IF(ILENSP.GT.NMAX)THEN
 PRINT*,'ERREUR 1.4 : DIMENSION MEMOIRE INSUFFISANTE, ILEN=',ILENSP
 CALL ABOR1('ERREUR 1.4 : DIMENSION MEMOIRE INSUFFISANTE')
  STOP
ENDIF

DO IPERT=1, NBPERT
!
  ZPER(:)=0.0_JPRB
  ZBAS(:)=0.0_JPRB
  ZOUT(:)=0.0_JPRB
  ZBMP(:)=0.0_JPRB
  ZBMM(:)=0.0_JPRB
!
  IF(NARG<3) THEN
    WRITE(CPER,FMT='(I3.3)') IPERT
    CNAME='ICHR_'//TRIM(ADJUSTL(CPER))
    print*,'cname=',cname
    NUMFIC=21_JPIM
    CALL FAITOU(IREP,NUMFIC,.TRUE.,CNAME,'OLD',.TRUE.,&
    &              .TRUE.,2,1,1,CADRE1)
    CALL LFIMST(IREP,NUMFIC,.FALSE.)
    CALL FADIES(IREP,NUMFIC,IDATEF)
  ENDIF
!
! enregistrement des parametres de cadre1.out
!
!*       0.    Get software limits
!              -------------------
!
  CALL FALIMU(IIMAXLEV,IIMAXTRUNC,IIMAXGL,IIMAXLON)
  ALLOCATE(IINLOPA(IIMAXGL))
  ALLOCATE(IINOZPA(IIMAXGL))
  ALLOCATE(ZZSINLA(IIMAXGL))
  ALLOCATE(ZZVALH(0:IIMAXLEV))
  ALLOCATE(ZZVBH(0:IIMAXLEV))
  
!*       1.    Read file characteristics
!              -------------------------
! 
  CALL FACIES(CADRE1,IITYPTR,ZZSLAPO,ZZCLOPO,ZZSLOPO,ZZCODIL,&
   & IITRONC,IINLATI,IINXLON,IINLOPA,IINOZPA,ZZSINLA,IINIVER,ZZREF,&
   & ZZVALH,ZZVBH,LLLGARD)  
!
  IPLUS=2*IPERT-1
  WRITE(CPER,FMT='(I3.3)') IPLUS
  CNAME='ICFC_'//TRIM(ADJUSTL(CPER))
  print*,'cname=',cname
  NUMFIC=22_JPIM
  CALL FAITOU(IREP,NUMFIC,.TRUE.,CNAME,'OLD',.TRUE.,&
  &              .TRUE.,2,1,1,CADRE2)
  CALL LFIMST(IREP,NUMFIC,.FALSE.)
  CALL FADIES(IREP,NUMFIC,IDATEF)
  
  IF(NARG/=2) THEN
    CNAME='BMHR_'//TRIM(ADJUSTL(CPER))
    print*,'cname=',cname
    NUMFIC=32_JPIM
    CALL FAITOU(IREP,NUMFIC,.TRUE.,CNAME,'OLD',.TRUE.,&
  &              .TRUE.,2,1,1,CADRE3)
  ENDIF
!
  IMOINS=2*IPERT
  WRITE(CPER,FMT='(I3.3)') IMOINS
  CNAME='ICFC_'//TRIM(ADJUSTL(CPER))
  print*,'cname=',cname
  NUMFIC=23_JPIM
  CALL FAITOU(IREP,NUMFIC,.TRUE.,CNAME,'OLD',.TRUE.,&
 &              .TRUE.,2,1,1,CADRE2)
  CALL LFIMST(IREP,NUMFIC,.FALSE.)
  CALL FADIES(IREP,NUMFIC,IDATEF)
  
  IF(NARG/=2) THEN
    CNAME='BMHR_'//TRIM(ADJUSTL(CPER))
    print*,'cname=',cname
    NUMFIC=33_JPIM
    CALL FAITOU(IREP,NUMFIC,.TRUE.,CNAME,'OLD',.TRUE.,&
  &              .TRUE.,2,1,1,CADRE3)
  ENDIF
!
!
! EVALUATION ET COMPARAISON DES CADRES (CADRE1 ET CADRE2) AVEC TOLERANCE ZEPS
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
!            2. CALCUL DES ETATS INITIAUX PERTURBES
!
  DO JVAR=1,NVAR
    PRINT*,'JVAR=',JVAR
    CNOM=CVAR(JVAR)
    PRINT*,CNOM
    DO JLEV=1,NBLEV(JVAR)
      PRINT*,'JLEV=',JLEV
      IF (JVAR==1) THEN
        CPREF='SURF'
      ELSE
        WRITE(CNUM,'(I3.3)') JLEV
        CPREF='S'//CNUM
      ENDIF
      CFI=CPREF//TRIM(ADJUSTL(CNOM))
      
      IF(NARG<3) THEN
        CALL LFINFO(IREP,20,CFI,IBAS,IPOS)
        CALL FACILE(IREP,20,CPREF,JLEV,CNOM,ZPER   ,.TRUE.)
      
        CALL LFINFO(IREP,21,CFI,IBAS,IPOS)
        CALL FACILE(IREP,21,CPREF,JLEV,CNOM,ZANA   ,.TRUE.)
      ELSE
        RCOEFVS=0_JPIM
        ZPER(:)=0.0_JPRB
        ZANA(:)=0.0_JPRB
      ENDIF
      
      CALL LFINFO(IREP,22,CFI,IBAS,IPOS)
      CALL FACILE(IREP,22,CPREF,JLEV,CNOM,ZBAS   ,.TRUE.)
      
      IF(NARG/=2) THEN
        CALL LFINFO(IREP,32,CFI,IBAS,IPOS)
        CALL FACILE(IREP,32,CPREF,JLEV,CNOM,ZBMP   ,.TRUE.)

        CALL LFINFO(IREP,33,CFI,IBAS,IPOS)
        CALL FACILE(IREP,33,CPREF,JLEV,CNOM,ZBMM   ,.TRUE.)
      ELSE
        RCOEFBM=0_JPIM
        ZBMP=0.0_JPRB
        ZBMM=0.0_JPRB
      ENDIF
      
      ZOUT=ZBAS + RCOEFVS*(ZPER-ZANA)+ RCOEFBM*(ZBMP-ZBMM)
      CALL FAIENC(IREP,22,CPREF,JLEV,CNOM,ZOUT,.TRUE.)
      
      ZOUT=ZBAS - RCOEFVS*(ZPER-ZANA)- RCOEFBM*(ZBMP-ZBMM)
      CALL FAIENC(IREP,23,CPREF,JLEV,CNOM,ZOUT,.TRUE.)
      ZOUT=0.0_JPRB
      ZPER=0.0_JPRB
      ZBAS=0.0_JPRB
    ENDDO
  ENDDO
!
!        3. FERMETURE DES FICHIERS
!
  IF(NARG<3) THEN
    CALL FAIRME(IREP,21,'UNKNOWN')
    CLOSE(21)
  ENDIF
  
  DO INUM=3, 4
    NUMFIC=19_JPIM+INUM
    CALL FAIRME(IREP,NUMFIC,'UNKNOWN')
    CLOSE(NUMFIC)
  ENDDO
  
  IF(NARG/=2) THEN
    CALL FAIRME(IREP,32,'UNKNOWN')
    CLOSE(32)
    CALL FAIRME(IREP,33,'UNKNOWN')
    CLOSE(33)
  ENDIF

  DEALLOCATE(IINLOPA)
  DEALLOCATE(IINOZPA)
  DEALLOCATE(ZZSINLA)
  DEALLOCATE(ZZVALH)
  DEALLOCATE(ZZVBH)
ENDDO
CALL FAIRME(IREP,20,'UNKNOWN')
CLOSE(20)
!
!STOP'FIN CREATION DES ETATS INITIAUX PERTURBES'
END
