MODULE PSEUDO_MOD
  !
  ! Version 2007.0116 by JD GRIL
  ! Modifs for long forecasts by J.Masek
  !
#include "mykind.h"
  !
  USE PARKIND1, ONLY : JPIM, JPRB
  USE EGGANGLES, ONLY : LOLA
  USE CONSTANTES_STANDART, ONLY : LENNF, LENCH, CDEGR, CFORM, TABSK, TEMP1, TEMP2, TEMP4, TEMP3, MS2KT, GTM, FPI
  USE DATAS_FA, ONLY : ALIFA, FACAD
  USE NEW_TYPES, ONLY : FACAD, VALOUTEGGX, XY_COORD
  USE CADRE_FA, ONLY : FRMFA, DATA_FA_CAD, PRINT_DATA_FA 
  USE STRING_CONVERT, ONLY : NAME_FILE, I2STR
  USE EGGX_TOOLS, ONLY : OUTEGGX, NEAREST_POINTS
  USE DEBUG_MOD, ONLY : FREE_FILEID

  IMPLICIT NONE

  TYPE GEOIN_DATA
     REAL(KIND=JPRB)                                         :: LON, LAT
     CHARACTER(LEN=2_JPIM)                                   :: PAYS
     CHARACTER(LEN=3_JPIM)                                   :: STATION
  END TYPE GEOIN_DATA

  TYPE HEADER
     INTEGER(KIND=JPIM)                                      :: X, Y, I, YY, MM, JJ, RES, ECH
     TYPE(GEOIN_DATA)                                        :: POS
     REAL(KIND=JPRB)                                         :: HAUT, GM, GNX
  END TYPE HEADER

  TYPE DATAS
     CHARACTER(LEN=5_JPIM)                                   :: NNPPP, TTTDD, DDFFF
  END TYPE DATAS

  TYPE PSEUDO
     TYPE(HEADER)                                            :: ENTETE
     TYPE(DATAS), DIMENSION(:), POINTER                      :: DONNEES
     INTEGER(KIND=JPIM)                                      :: LVLD
  END TYPE PSEUDO

  CHARACTER(LEN=LENCH), DIMENSION(1_JPIM:10_JPIM), PARAMETER :: TC = (/'SPECSURFGEOPOTEN', &
       'SURFPRESSION    ', &
       'CLSTEMPERATURE  ', &
       'CLSVENT.ZONAL   ', &
       'CLSVENT.MERIDIEN', &
       'CLSHUMI.SPECIFIQ', &
       'SLVLWIND.U.PHYS ', &
       'SLVLWIND.V.PHYS ', &
       'SLVLTEMPERATURE ', &
       'SLVLHUMI.SPECIFI'/)

CONTAINS

  INTEGER(KIND=JPIM) FUNCTION PSEUDO_TEMP (NARG) RESULT (IRROR)

    INTEGER(KIND=JPIM), INTENT(IN)                           :: NARG

    TYPE(PSEUDO), DIMENSION(:), POINTER                        :: PSEUDO_U
    TYPE(FACAD)                                                :: VALCAD
    TYPE(VALOUTEGGX)                                           :: VALOEGG
    INTEGER(KIND=JPIM)                                         :: NBC = LENNF, IU, IR, OU, I, DEB, FLGO
    CHARACTER(LEN=LENNF)                                       :: CI
    LOGICAL                                                    :: FLGF

    !
    ! A cause du compilateur hp jusqu a la version 2.5.3
    ! ou il faut utiliser le getarg de la lib77 (avec +U77)
    !
    _EXTERN1_(IARGC, GETARG)

    ! DEBUT DU CODE PROGRAMME
    IRROR= 0_JPIM
    IU   = FREE_FILEID(11_JPIM)
    FLGF = .FALSE.
    SELECT CASE(NARG)
    CASE (1_JPIM)
       CALL GETARG(1_JPIM,CI)
       IF ((TRIM(CI) == 'SO').OR.(TRIM(CI) == 'FO').OR.(TRIM(CI) == 'FF')) THEN
          PRINT*, " LE NOM D'UN FICHIER NE PEUT CORRESPONDRE A CES NOMS CLEFS."
          PRINT*, 'SI LE PREMIER ARGUMENT EST SO OU FO OU FF,'
          PRINT*, 'IL SPECIFIE LE TYPE DE SORTIE :'
          PRINT*, '  - SO : SORTIE STANDARD'
          PRINT*, '  - FO : SORTIE DANS UN FICHIER POUR CHAQUE FICHIER'
          PRINT*, "         D'ENTREE NOMME PSEUDO.FICINPUT"
          PRINT*, '  - FF : SORTIE DANS UN FICHIER POUR TOUS LES FICHIERS'
          PRINT*, "         D'ENTREE NOMME PSEUDOUT"
          PRINT*, "SINON IL CORRESPOND A UN FICHIER D'ENTREE, LA SORTIE"
          PRINT*, "ETANT EFFECTUEE DANS LE TYPE FF."
          PRINT*, "(LES AUTRES ARGUMENTS SERONT PRIS COMME DES FICHIERS)."
          IRROR=-3_JPIM
          RETURN
       ELSE
          DEB  = 1_JPIM
          FLGO = 3_JPIM
       END IF
    CASE (2_JPIM:)
       CALL GETARG(1_JPIM,CI)
       IF (TRIM(CI) == 'SO') THEN
          FLGO = 1_JPIM
          DEB  = 2_JPIM
       ELSE IF (TRIM(CI) == 'FO') THEN
          FLGO = 2_JPIM
          DEB  = 2_JPIM
       ELSE IF (TRIM(CI) == 'FF') THEN
          FLGO = 3_JPIM
          DEB  = 2_JPIM
       ELSE
          DEB  = 1_JPIM
          FLGO = 3_JPIM
       END IF
    CASE DEFAULT
       PRINT*, "IL FAUT AU MOINS 1 ARGUMENT."
       IRROR=-1_JPIM
       RETURN
    END SELECT
    OU = FREE_FILEID(IU+1)
    DO I=DEB,NARG
       NULLIFY(PSEUDO_U)
       CALL GETARG(I,CI)
       CALL DATA_FA_CAD(IR, IU, CI, VALCAD, FLGF)
       CALL PRINT_DATA_FA(VALCAD,CDEGR,'INFO.' // NAME_FILE(CI))
       VALOEGG = OUTEGGX(VALCAD)
       CALL INIT_PSEUDO(PSEUDO_U, VALCAD, IU+2)
       CALL FILL_HEADER(IU, PSEUDO_U, VALCAD, VALOEGG)
       CALL FILL_DATAS(IU, PSEUDO_U, VALCAD)
       SELECT CASE(FLGO)
       CASE(1_JPIM)
          OU = 6_JPIM
          CALL PRINT_PSEUDO(OU, PSEUDO_U, VALCAD%NLEV, NBC)
       CASE(2_JPIM)
          CALL PRINT_PSEUDO(OU, PSEUDO_U, VALCAD%NLEV, NBC, 'PSEUDO.' // NAME_FILE(CI))
       CASE(3_JPIM)
          CALL PRINT_PSEUDO(OU, PSEUDO_U, VALCAD%NLEV, NBC, 'PSEUDOUT')
       END SELECT
       IF (FLGF.NEQV.FRMFA(IU, FLGF)) THEN
          PRINT*, "PROBLEME DE FERMETURE PAR FAIRME"
          IRROR=-2_JPIM
          RETURN
       END IF
       DEALLOCATE (PSEUDO_U)
    END DO
    IF (FLGO == 3_JPIM) CLOSE (OU)
    ! FIN DU CODE PROGRAMME
  END FUNCTION PSEUDO_TEMP
  !************************************
  SUBROUTINE PRINT_PSEUDO(OUNIT, PSEUDO_UO, NLV, NCOL, NFILE)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: OUNIT, NLV, NCOL
    TYPE(PSEUDO), DIMENSION(:), POINTER                      :: PSEUDO_UO
    CHARACTER(LEN=*), OPTIONAL, INTENT(IN)                   :: NFILE
    INTEGER(KIND=JPIM)                             :: I, HEURE, NCHB, NCHD, NCHL, NBLB, NBLD, DEB, FIN, J, H, COMPTEUR=0_JPIM
    CHARACTER(LEN=(24_JPIM*NLV)+54_JPIM)           :: BB, DD

    IF (PRESENT(NFILE)) THEN
       IF (COMPTEUR == 0_JPIM) THEN
          OPEN(OUNIT,FILE=NFILE,FORM=CFORM)
       END IF
       IF (NFILE == 'PSEUDOUT') THEN
          COMPTEUR = COMPTEUR + 1_JPIM
       END IF
    END IF
    DO I=1_JPIM,SIZE(PSEUDO_UO)
       HEURE = PSEUDO_UO(I)%ENTETE%ECH
       BB(1_JPIM:48_JPIM)  = ' IIBB ' // PSEUDO_UO(I)%ENTETE%POS%PAYS // PSEUDO_UO(I)%ENTETE%POS%STATION //&
            ' ' // I2STR((1000_JPIM*(PSEUDO_UO(I)%ENTETE%JJ + 50_JPIM))+(10_JPIM*PSEUDO_UO(I)%ENTETE%RES) +&
            100009_JPIM,5_JPIM) // ' ' // I2STR(98000_JPIM+HEURE,5_JPIM) // ' ' // &
            MARSDN(PSEUDO_UO(I)%ENTETE%POS%LON,PSEUDO_UO(I)%ENTETE%POS%LAT) // &
            I2STR((NINT(PSEUDO_UO(I)%ENTETE%HAUT) * 10_JPIM) + 100001_JPIM,5_JPIM) // ' '
       DD(1_JPIM:48_JPIM)  = BB(1_JPIM:48_JPIM)
       DD(4_JPIM:5_JPIM)   = 'DD'
       DD(17_JPIM:17_JPIM) = '/'
       DO H=0_JPIM,1_JPIM
          IF(H == 0_JPIM) THEN
             DEB = 49_JPIM
             FIN = DEB+11_JPIM
             BB(DEB:FIN) = PSEUDO_UO(I)%DONNEES(0_JPIM)%NNPPP // ' ' // PSEUDO_UO(I)%DONNEES(0_JPIM)%TTTDD // ' '
          ELSE
             DEB = FIN+1_JPIM
             FIN = FIN+6_JPIM
             BB(DEB:FIN) = '21212 '
             DEB = FIN+1_JPIM
             FIN = FIN+12_JPIM
             BB(DEB:FIN) = PSEUDO_UO(I)%DONNEES(0_JPIM)%NNPPP // ' ' // PSEUDO_UO(I)%DONNEES(0_JPIM)%DDFFF // ' '
          END IF
          DO J=NLV,PSEUDO_UO(I)%LVLD + 1_JPIM,-1_JPIM
             DEB = FIN+1_JPIM
             FIN = FIN+12_JPIM
             IF(H == 0_JPIM) THEN
                BB(DEB:FIN) = PSEUDO_UO(I)%DONNEES(J)%NNPPP // ' ' // PSEUDO_UO(I)%DONNEES(J)%TTTDD // ' '
             ELSE
                BB(DEB:FIN) = PSEUDO_UO(I)%DONNEES(J)%NNPPP // ' ' // PSEUDO_UO(I)%DONNEES(J)%DDFFF // ' '
             END IF
          END DO
       END DO
       BB(FIN:FIN) = '='
       DO H=0_JPIM,1_JPIM
          IF(H == 0_JPIM) THEN
             DEB = 37_JPIM
             FIN = DEB+11_JPIM
          ELSE
             DEB = FIN+1_JPIM
             FIN = FIN+6_JPIM
             DD(DEB:FIN) = '21212 '
          END IF
          DO J=PSEUDO_UO(I)%LVLD,1_JPIM,-1_JPIM
             DEB = FIN+1_JPIM
             FIN = FIN+12_JPIM
             IF(H == 0_JPIM) THEN
                DD(DEB:FIN) = PSEUDO_UO(I)%DONNEES(J)%NNPPP // ' ' // PSEUDO_UO(I)%DONNEES(J)%TTTDD // ' '
             ELSE
                DD(DEB:FIN) = PSEUDO_UO(I)%DONNEES(J)%NNPPP // ' ' // PSEUDO_UO(I)%DONNEES(J)%DDFFF // ' '
             END IF
          END DO
       END DO
       DD(FIN:FIN) = '='
       NCHB = 24_JPIM*(NLV - PSEUDO_UO(I)%LVLD + 1_JPIM) + 54_JPIM
       NCHD = 24_JPIM*PSEUDO_UO(I)%LVLD + 54_JPIM
       NCHL = 6_JPIM*(NCOL/6_JPIM)
       NBLB = (NCHB/NCHL) + 1_JPIM
       NBLD = (NCHD/NCHL) + 1_JPIM
       FIN  = 0_JPIM
       DO J=1_JPIM,NBLB
          DEB = FIN+1_JPIM
          FIN = MIN(NCHL*J,NCHB)
          WRITE(OUNIT,*) BB(DEB:FIN)
       END DO
       FIN = 0_JPIM
       DO J=1_JPIM,NBLD
          DEB = FIN+1_JPIM
          FIN = MIN(NCHL*J,NCHD)
          WRITE(OUNIT,*) DD(DEB:FIN)
       END DO
    END DO
    IF ((PRESENT(NFILE)).AND.(COMPTEUR == 0_JPIM)) CLOSE(OUNIT) ! non pseudout
  END SUBROUTINE PRINT_PSEUDO
  !************************************
  FUNCTION MARSDN(LON,LAT) RESULT (MAO)
    REAL(KIND=JPRB), INTENT(IN)                              :: LON, LAT
    CHARACTER(LEN=18_JPIM)                                   :: MAO
    INTEGER(KIND=JPIM)                             :: IO, IA, MMM, FC, SC

    IO  = NINT(LON * 10.0_JPRB)
    IA  = NINT(LAT * 10.0_JPRB)
    MMM = ((36_JPIM*((IA/100_JPIM)+1_JPIM))-(IO/100_JPIM))*100_JPIM
    FC  = ((IA-((IA/100_JPIM)*100_JPIM))/10_JPIM)*10_JPIM
    SC  = (IO-((IO/100_JPIM)*100_JPIM))/10_JPIM
    MMM = FC + SC + MMM + 100000_JPIM
    FC  = 1_JPIM
    SC  = 1_JPIM
    IF((IO >= 0_JPIM).AND.(IO <= 1800_JPIM)) FC = -1_JPIM
    IF(IA >= 0_JPIM) SC = 3_JPIM
    MAO = I2STR(99000_JPIM+ABS(IA),5_JPIM)//' '//I2STR(((4_JPIM+(FC*SC)) * 10000_JPIM)+IO,5_JPIM)//' '//I2STR(MMM,5_JPIM)//' '
  END FUNCTION MARSDN
  !************************************
  SUBROUTINE FILL_DATAS(IUNIT, PSEUDO_UI, VCAD)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: IUNIT
    TYPE(PSEUDO), DIMENSION(:), POINTER                      :: PSEUDO_UI
    TYPE(FACAD), INTENT(IN)                                  :: VCAD

    INTEGER(KIND=JPIM), DIMENSION(:,:), ALLOCATABLE :: ITFQD
    INTEGER(KIND=JPIM)                              :: P, L, PLEV, INDL
    REAL(KIND=JPRB)                                 :: A
    REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE    :: UD2, TMP, TMP1
    CHARACTER(LEN=LENCH)                            :: FIELDN
    CHARACTER(LEN=3_JPIM)                           :: CLVL
    LOGICAL                                         :: LFLV

    ALLOCATE(UD2(1_JPIM:VCAD%VAREGG%INDICES%NDLON,1_JPIM:VCAD%VAREGG%INDICES%NDGL))
    ALLOCATE(TMP1(1_JPIM:SIZE(PSEUDO_UI),0_JPIM:VCAD%NLEV+1_JPIM))
    ! CALCUL PRESSION
    UD2(:,:) = ALIFA(IUNIT, VCAD, TC(2_JPIM))
    UD2(:,:) = EXP(UD2(:,:))
    DO P=1_JPIM,SIZE(PSEUDO_UI)
       INDL = 100000_JPIM
       LFLV = .FALSE.
       TMP1(P,0_JPIM) = UD2(PSEUDO_UI(P)%ENTETE%X,PSEUDO_UI(P)%ENTETE%Y)
       PLEV = IFORP(NINT(TMP1(P,0_JPIM)))+INDL
       PSEUDO_UI(P)%DONNEES(0_JPIM)%NNPPP = I2STR(PLEV,5_JPIM)
       TMP1(P,VCAD%NLEV+1_JPIM) = TMP1(P,0_JPIM)*VCAD%HB%HYB(VCAD%NLEV+1_JPIM)+VCAD%PREREF*VCAD%HA%HYB(VCAD%NLEV+1_JPIM)
       DO L=VCAD%NLEV,1_JPIM,-1_JPIM
          TMP1(P,L) = TMP1(P,0_JPIM)*VCAD%HB%HYB(L)+VCAD%PREREF*VCAD%HA%HYB(L)
          A = TMP1(P,L)
          TMP1(P,L) = XINLO(TMP1(P,VCAD%NLEV+1_JPIM),TMP1(P,L))
          TMP1(P,VCAD%NLEV+1_JPIM) = A
          INDL = INDL + 11000_JPIM
          IF (MOD(INDL,10000_JPIM) == 0_JPIM) INDL = INDL + 1000_JPIM
          PLEV = IFORP(NINT(TMP1(P,L)))
          IF ((PLEV < 0_JPIM).AND.(.NOT.LFLV)) THEN
             INDL = 111000_JPIM
             PSEUDO_UI(P)%LVLD = L
             LFLV = .TRUE.
          END IF
          PLEV = ABS(PLEV)+INDL
          PSEUDO_UI(P)%DONNEES(L)%NNPPP = I2STR(PLEV,5_JPIM)
       END DO
    END DO
    ! CALCUL TEMPERATURE
    ALLOCATE(TMP(1_JPIM:2_JPIM,1_JPIM:SIZE(PSEUDO_UI)))
    ALLOCATE(ITFQD(1_JPIM:2_JPIM,1_JPIM:SIZE(PSEUDO_UI)))
    DO L=VCAD%NLEV,0_JPIM,-1_JPIM
       IF (L == 0_JPIM) THEN
          FIELDN = TC(3_JPIM)
       ELSE
          INDL = 1000_JPIM + L
          CLVL = I2STR(INDL,3_JPIM)
          FIELDN = TC(9_JPIM)(1_JPIM:1_JPIM) // CLVL // TC(9_JPIM)(5_JPIM:LENCH)
       END IF
       UD2(:,:) = ALIFA(IUNIT, VCAD, FIELDN)
       UD2(:,:) = (UD2(:,:)-TABSK) * 10.0_JPRB
       DO P=1_JPIM,SIZE(PSEUDO_UI)
          TMP(1_JPIM,P) = UD2(PSEUDO_UI(P)%ENTETE%X,PSEUDO_UI(P)%ENTETE%Y)
       END DO
       ITFQD(1_JPIM,:) = NINT(TMP(1_JPIM,:))
       WHERE  (((ITFQD(1_JPIM,:) < 0_JPIM).AND.(MOD(ITFQD(1_JPIM,:),2_JPIM) == 0_JPIM)).OR.&
            ((ITFQD(1_JPIM,:) >= 0_JPIM).AND.(MOD(ITFQD(1_JPIM,:),2_JPIM) == 1_JPIM))) &
            ITFQD(1_JPIM,:) = ITFQD(1_JPIM,:)-1_JPIM
       IF (L == 0_JPIM) THEN
          FIELDN = TC(6_JPIM)
       ELSE
          FIELDN = TC(10_JPIM)(1_JPIM:1_JPIM) // CLVL // TC(10_JPIM)(5_JPIM:LENCH)
       END IF
       UD2(:,:) = ALIFA(IUNIT, VCAD, FIELDN)
       DO P=1_JPIM,SIZE(PSEUDO_UI)
          TMP(2_JPIM,P) = UD2(PSEUDO_UI(P)%ENTETE%X,PSEUDO_UI(P)%ENTETE%Y)
       END DO
       WHERE (TMP(2_JPIM,:) <= 0.0_JPRB)
          ITFQD(2_JPIM,:) = -7_JPIM
       ELSEWHERE
          TMP(2_JPIM,:) = TMP(2_JPIM,:)/((1.0_JPRB-TMP(2_JPIM,:)) * TEMP1)
          TMP(2_JPIM,:) = ((TMP1(:,L)/100.0_JPRB) * TMP(2_JPIM,:))/(TMP(2_JPIM,:)+1.0_JPRB)
          TMP(2_JPIM,:) = LOG10(TMP(2_JPIM,:)/TEMP2)
          TMP(2_JPIM,:) = DIM(TMP(1_JPIM,:)/10.0_JPRB,((TEMP3*TMP(2_JPIM,:))/(TEMP4-TMP(2_JPIM,:))))
       END WHERE
       WHERE (( TMP(2_JPIM,:) >= 0.0_JPRB ).AND.( TMP(2_JPIM,:) <= 5.0_JPRB )) ITFQD(2_JPIM,:) = NINT(TMP(2_JPIM,:) * 10.0_JPRB)
       WHERE (( TMP(2_JPIM,:) > 5.0_JPRB ).AND.( TMP(2_JPIM,:) < 49.5_JPRB ))  ITFQD(2_JPIM,:) = NINT(TMP(2_JPIM,:) + 50.0_JPRB)
       WHERE ( TMP(2_JPIM,:) >= 49.5_JPRB ) ITFQD(2_JPIM,:) = -8_JPIM
       WHERE (( ITFQD(2_JPIM,:) > 50_JPIM ).AND.( ITFQD(2_JPIM,:) < 56_JPIM)) ITFQD(2_JPIM,:) = 50_JPIM
       DO P=1_JPIM,SIZE(PSEUDO_UI)
          IF (ITFQD(2_JPIM,P)<0_JPIM) THEN
             PSEUDO_UI(P)%DONNEES(L)%TTTDD = I2STR(1000_JPIM+ABS(ITFQD(1_JPIM,P)),3_JPIM) // '//'
          ELSE
             PSEUDO_UI(P)%DONNEES(L)%TTTDD = I2STR(1000_JPIM+ABS(ITFQD(1_JPIM,P)),3_JPIM) // &
                  I2STR(100_JPIM+ABS(ITFQD(2_JPIM,P)),2_JPIM)
          END IF
       END DO
    END DO
    DEALLOCATE(ITFQD)
    DEALLOCATE(TMP)
    DEALLOCATE(TMP1)
    ! CALCUL DU VENT
    ALLOCATE(ITFQD(1_JPIM:2_JPIM,1_JPIM:SIZE(PSEUDO_UI)))
    ALLOCATE(TMP(1_JPIM:3_JPIM,1_JPIM:SIZE(PSEUDO_UI)))
    DO L=VCAD%NLEV,0_JPIM,-1_JPIM
       IF (L == 0_JPIM) THEN
          FIELDN = TC(4_JPIM)
          UD2(:,:) = ALIFA(IUNIT, VCAD, FIELDN)
          DO P=1_JPIM,SIZE(PSEUDO_UI)
             TMP(1_JPIM,P) = UD2(PSEUDO_UI(P)%ENTETE%X,PSEUDO_UI(P)%ENTETE%Y)
          END DO
          FIELDN = TC(5_JPIM)
          UD2(:,:) = ALIFA(IUNIT, VCAD, FIELDN)
          DO P=1_JPIM,SIZE(PSEUDO_UI)
             TMP(2_JPIM,P) = UD2(PSEUDO_UI(P)%ENTETE%X,PSEUDO_UI(P)%ENTETE%Y)
          END DO
       ELSE
          INDL = 1000_JPIM + L
          CLVL = I2STR(INDL,3_JPIM)
          FIELDN = TC(7_JPIM)(1_JPIM:1_JPIM) // CLVL // TC(7_JPIM)(5_JPIM:LENCH)
          UD2(:,:) = ALIFA(IUNIT, VCAD, FIELDN)
          DO P=1_JPIM,SIZE(PSEUDO_UI)
             TMP(1_JPIM,P) = UD2(PSEUDO_UI(P)%ENTETE%X,PSEUDO_UI(P)%ENTETE%Y)
          END DO
          FIELDN   = TC(8_JPIM)(1_JPIM:1_JPIM) // CLVL // TC(8_JPIM)(5_JPIM:LENCH)
          UD2(:,:) = ALIFA(IUNIT, VCAD, FIELDN)
          DO P=1_JPIM,SIZE(PSEUDO_UI)
             TMP(2_JPIM,P) = UD2(PSEUDO_UI(P)%ENTETE%X,PSEUDO_UI(P)%ENTETE%Y)
          END DO
       END IF
       TMP(3_JPIM,:) = ATAN(TMP(2_JPIM,:)/TMP(1_JPIM,:))
       WHERE (TMP(1_JPIM,:) < 0.0_JPRB) TMP(3_JPIM,:) = TMP(3_JPIM,:)+FPI()
       TMP(3_JPIM,:) = FPI(3.0_JPRB/2.0_JPRB)-TMP(3_JPIM,:)
       TMP(3_JPIM,:) = FPI(2.0_JPRB)+TMP(3_JPIM,:) - PSEUDO_UI(:)%ENTETE%GNX
       TMP(3_JPIM,:) = MOD(TMP(3_JPIM,:),FPI(2.0_JPRB))
       ITFQD(2_JPIM,:) = NINT(TMP(3_JPIM,:)/FPI(1.0_JPRB/180.0_JPRB))
       ITFQD(1_JPIM,:) = MOD(ITFQD(2_JPIM,:),10_JPIM)
       ITFQD(2_JPIM,:) = 10_JPIM*(ITFQD(2_JPIM,:)/10_JPIM)
       WHERE (ITFQD(1_JPIM,:) > 2_JPIM) ITFQD(2_JPIM,:) = ITFQD(2_JPIM,:)+5_JPIM
       WHERE (ITFQD(1_JPIM,:) > 7_JPIM) ITFQD(2_JPIM,:) = ITFQD(2_JPIM,:)+5_JPIM
       TMP(3_JPIM,:) = SQRT((TMP(1_JPIM,:) ** 2_JPIM)+(TMP(2_JPIM,:) ** 2_JPIM))*MS2KT
       ! BUG MODIFIE LE 7/5/99 LES VENTS DES FICHIERS ICMSH SONT DEJA PHYSIQUES
       ! TMP(3_JPIM,:) = TMP(3_JPIM,:) * PSEUDO_UI(:)%ENTETE%GM
       ITFQD(1_JPIM,:) =  NINT(TMP(3_JPIM,:))
       WHERE (ITFQD(2_JPIM,:) == 0_JPIM) ITFQD(2_JPIM,:) = 360_JPIM
       WHERE (ITFQD(1_JPIM,:) == 0_JPIM) ITFQD(2_JPIM,:) = 0_JPIM
       DO P=1_JPIM,SIZE(PSEUDO_UI)
          PSEUDO_UI(P)%DONNEES(L)%DDFFF = I2STR(100000_JPIM+(100_JPIM*ITFQD(2_JPIM,P)+ITFQD(1_JPIM,P)),5_JPIM)
       END DO
    END DO
    DEALLOCATE(ITFQD)
    DEALLOCATE(TMP)
    DEALLOCATE(UD2)
  END SUBROUTINE FILL_DATAS
  !************************************
  FUNCTION IFORP(IP) RESULT (IR)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: IP
    INTEGER(KIND=JPIM)                                       :: IR

    IF(IP < 10000_JPIM) THEN
       IR = -IP/10_JPIM
    ELSE
       IR = IP/100_JPIM
       IF(IR >= 1000_JPIM) IR = IR - 1000_JPIM
    END IF
  END FUNCTION IFORP
  !************************************
  FUNCTION XINLO(DC,DA) RESULT (DR)
    REAL(KIND=JPRB), INTENT(IN)                              :: DC,DA
    REAL(KIND=JPRB)                                          :: DR

    IF(DA == 0.0_JPRB) THEN
       DR = DC * LOG(DC)
    ELSE
       DR = (DC * LOG(DC))-(DA * LOG(DA))
    END IF
    DR = (DR/(DC-DA))-1_JPIM
    DR = EXP(DR)
  END FUNCTION XINLO
  !************************************
  SUBROUTINE FILL_HEADER(IUNIT, PSEUDO_UI, VCAD, VOEG)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: IUNIT
    TYPE(PSEUDO), DIMENSION(:), POINTER                      :: PSEUDO_UI
    TYPE(FACAD), INTENT(IN)                                  :: VCAD
    TYPE(VALOUTEGGX), INTENT(IN)                             :: VOEG

    INTEGER(KIND=JPIM)                             :: IR, I
    TYPE(LOLA)                                     :: TMP_LI, TMP_LO
    TYPE(XY_COORD)                                 :: TMP_PT
    REAL(KIND=JPRB), DIMENSION(:,:), POINTER       :: GRPREL

    IR = 0_JPIM
    NULLIFY(GRPREL)
    ALLOCATE(GRPREL(1_JPIM:VCAD%VAREGG%INDICES%NDLON,1_JPIM:VCAD%VAREGG%INDICES%NDGL))
    GRPREL = ALIFA(IUNIT, VCAD, TC(1_JPIM))
    WHERE (GRPREL < 0.0_JPRB) GRPREL = 0.0_JPRB
    DO I=1_JPIM, SIZE(PSEUDO_UI)
       TMP_LI%LON = PSEUDO_UI(I)%ENTETE%POS%LON
       TMP_LI%LAT = PSEUDO_UI(I)%ENTETE%POS%LAT
       CALL NEAREST_POINTS(IR, VCAD%VAREGG, VOEG, TMP_LI, TMP_LO, TMP_PT)
       PSEUDO_UI(I)%ENTETE%POS%LON = TMP_LO%LON
       PSEUDO_UI(I)%ENTETE%POS%LAT = TMP_LO%LAT
       PSEUDO_UI(I)%ENTETE%X   = TMP_PT%X
       PSEUDO_UI(I)%ENTETE%Y   = TMP_PT%Y
       PSEUDO_UI(I)%ENTETE%I   = (TMP_PT%Y - 1_JPIM)*VCAD%VAREGG%INDICES%NDLON + TMP_PT%X
       PSEUDO_UI(I)%ENTETE%YY  = VCAD%DATEC%AA
       PSEUDO_UI(I)%ENTETE%MM  = VCAD%DATEC%MM
       PSEUDO_UI(I)%ENTETE%JJ  = VCAD%DATEC%JJ
       PSEUDO_UI(I)%ENTETE%RES = VCAD%DATEC%HH
       IF (VCAD%DATEC%IUE == 1_JPIM) THEN
          PSEUDO_UI(I)%ENTETE%ECH = VCAD%DATEC%CE1
       ELSE
          PRINT *, " PAS DE SPECIFICATION D'HEURE PAR L'INDICATEUR D'UNITE D'ECHANCE !!!"
          STOP
       END IF
       PSEUDO_UI(I)%ENTETE%HAUT = GRPREL(PSEUDO_UI(I)%ENTETE%X,PSEUDO_UI(I)%ENTETE%Y)*GTM
       PSEUDO_UI(I)%ENTETE%GM   = VOEG%PGM(PSEUDO_UI(I)%ENTETE%X,PSEUDO_UI(I)%ENTETE%Y)
       PSEUDO_UI(I)%ENTETE%GNX  = ASIN(VOEG%PGN(PSEUDO_UI(I)%ENTETE%X,PSEUDO_UI(I)%ENTETE%Y)%LON)
    END DO
    DEALLOCATE(GRPREL)
    NULLIFY(GRPREL)
  END SUBROUTINE FILL_HEADER
  !************************************
  SUBROUTINE INIT_PSEUDO(PSEUDO_UI, VCAD, IU)
    TYPE(PSEUDO), DIMENSION(:), POINTER                      :: PSEUDO_UI
    TYPE(FACAD), INTENT(IN)                                  :: VCAD
    INTEGER(KIND=JPIM), OPTIONAL                             :: IU

    INTEGER(KIND=JPIM)                             :: IUT
    TYPE(PSEUDO), DIMENSION(:), POINTER            :: PS_TEMP
    TYPE(GEOIN_DATA)                               :: G_D
    CHARACTER(29_JPIM),PARAMETER                   :: FORMREAD = '(1X,F6.2,1X,F6.2,1X,A2,1X,A3)'
    INTEGER(KIND=JPIM)                             :: ERR
    INTEGER(KIND=JPIM)                             :: IDIM

    IF (PRESENT(IU)) THEN
        IUT = IU
    ELSE
        IUT = 12_JPIM
    END IF
    IUT = FREE_FILEID(IUT)      

    NULLIFY(PS_TEMP)
    OPEN (UNIT=IUT,FILE='GEOIN',FORM=CFORM)
    LECT : DO
       READ (UNIT=IUT,FMT=FORMREAD,IOSTAT=ERR) G_D
       IF (( G_D%PAYS == '  ' ).OR.( G_D%STATION == '   ' )) CYCLE LECT
       IF ( ERR < 0_JPIM ) EXIT LECT
       IF (.NOT.ASSOCIATED(PSEUDO_UI)) THEN
          ALLOCATE(PSEUDO_UI(1_JPIM))
       ELSE
          ALLOCATE(PS_TEMP(SIZE(PSEUDO_UI)))
          PS_TEMP = PSEUDO_UI
          DEALLOCATE(PSEUDO_UI)
          NULLIFY(PSEUDO_UI)
          ALLOCATE(PSEUDO_UI(SIZE(PS_TEMP)+1_JPIM))
          PSEUDO_UI(1_JPIM:SIZE(PS_TEMP)) = PS_TEMP
          DEALLOCATE(PS_TEMP)
          NULLIFY(PS_TEMP)
       END IF
       PSEUDO_UI(SIZE(PSEUDO_UI))%ENTETE%POS = G_D
       IDIM=SIZE(PSEUDO_UI)
       ALLOCATE(PSEUDO_UI(IDIM)%DONNEES(0_JPIM:VCAD%NLEV))
    END DO LECT
    CLOSE(IUT)
  END SUBROUTINE INIT_PSEUDO

END MODULE PSEUDO_MOD
