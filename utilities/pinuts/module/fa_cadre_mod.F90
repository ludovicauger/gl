MODULE CADRE_FA
!
! Version 2006.0413 by JD GRIL
!
#include "mykind.h"
!
  USE PARKIND1, ONLY : JPIM, JPRB
  USE NEW_TYPES, ONLY : FACAD
  USE CONSTANTES_STANDART, ONLY : LENDD, LENNF, LENCH, CCADN, CCADS, OFCAS, CUNKW, MXLAT, MXLEV, MXIND, &
       CGRAD, CGRD3, CDEGR, CDEG3, CRADN, CRAD3, CFORM, CNEW, FPI
  USE DEBUG_MOD, ONLY : FREE_FILEID
  IMPLICIT NONE

CONTAINS

  SUBROUTINE CREATE_FA_CAD(KREP, IUNOUF, NEWCAFA, LFERM, CIDEN, COUF, LDNOMM, CDSTTU, LDERFA, LDIMST, KNIMES, MJPLAT)
    TYPE(FACAD), INTENT(IN)                                  :: NEWCAFA
    INTEGER(KIND=JPIM), INTENT(IN)                           :: IUNOUF
    INTEGER(KIND=JPIM), INTENT(OUT)                          :: KREP
    LOGICAL, INTENT(INOUT), OPTIONAL                         :: LFERM
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL                   :: COUF,CIDEN
    LOGICAL, INTENT(IN), OPTIONAL                            :: LDNOMM, LDERFA, LDIMST
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL                   :: CDSTTU
    INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                 :: KNIMES, MJPLAT 

    LOGICAL                                        :: LLG
    INTEGER(KIND=JPIM)                             :: TKNIMES, TMJPLAT
    INTEGER(KIND=JPIM), DIMENSION(LENDD)           :: IDATEF
    REAL(KIND=JPRB), DIMENSION(:), ALLOCATABLE     :: HYBA, HYBB, ZSINLA
    INTEGER(KIND=JPIM), DIMENSION(:), ALLOCATABLE  :: INLOPA, INOZPA
    REAL(KIND=JPRB)                                :: ZCLOPO, ZSLOPO       
    LOGICAL                                        :: TLDNOMM, TLDERFA, TLDIMST, TLFERM
    CHARACTER(LEN=LENNF)                           :: TCDSTTU, TCDIDEN, TCNOMF,  CNOM, CNOMN0 = CCADN
    INTEGER(KIND=JPIM),SAVE                        :: COMPTN=OFCAS

    CNOM   = TRIM(CNOMN0) // ACHAR(COMPTN) 
    COMPTN = COMPTN+1_JPIM

    ZCLOPO = 0.0_JPRB
    ZSLOPO = 0.0_JPRB
    LLG    = .FALSE.

    IF (PRESENT(COUF)) THEN
       TCNOMF = COUF
    ELSE
       TCNOMF = CNEW // NEWCAFA%CNOMF
    END IF

    IF (PRESENT(CIDEN)) THEN
       TCDIDEN = CIDEN
    ELSE
       TCDIDEN = NEWCAFA%CDIDEN
    END IF

    IF (PRESENT(LDNOMM)) THEN
       TLDNOMM = LDNOMM
    ELSE
       TLDNOMM = .TRUE.
    END IF

    IF (PRESENT(CDSTTU)) THEN
       TCDSTTU = TRIM(CDSTTU)
    ELSE
       TCDSTTU = CUNKW
    END IF

    IF (PRESENT(KNIMES)) THEN
       TKNIMES = KNIMES
    ELSE
       TKNIMES = 0_JPIM
    END IF

    IF (PRESENT(LDIMST)) THEN
       TLDIMST = LDIMST
    ELSE
       TLDIMST = .TRUE.
    END IF

    IF (PRESENT(LDERFA)) THEN
       TLDERFA = LDERFA
    ELSE
       TLDERFA = .TRUE.
    END IF

    IF (PRESENT(MJPLAT)) THEN
       TMJPLAT = MJPLAT
    ELSE
       TMJPLAT = MXLAT
    END IF

    IF (PRESENT(LFERM)) THEN   ! true or default => file close after call create_fa_cad
       TLFERM = LFERM          ! false           => file open  after call create_fa_cad
    ELSE
       TLFERM = .TRUE.
    END IF

    ALLOCATE(ZSINLA((1_JPIM+TMJPLAT)/2_JPIM))
    ALLOCATE(INLOPA((1_JPIM+TMJPLAT)/2_JPIM))
    ALLOCATE(INOZPA(MXIND))
    ALLOCATE(HYBA(0_JPIM:NEWCAFA%NLEV))
    ALLOCATE(HYBB(0_JPIM:NEWCAFA%NLEV))    
    INLOPA(1) = NEWCAFA%MS                   
    INLOPA(2) = NEWCAFA%KDOM                 
    INLOPA(3) = NEWCAFA%VAREGG%INDICES%NDLUN 
    INLOPA(4) = NEWCAFA%VAREGG%INDICES%NDLUX 
    INLOPA(5) = NEWCAFA%VAREGG%INDICES%NDGUN 
    INLOPA(6) = NEWCAFA%VAREGG%INDICES%NDGUX 
    INLOPA(7) = NEWCAFA%VAREGG%INDICES%NBZONL
    INLOPA(8) = NEWCAFA%VAREGG%INDICES%NBZONG
    ZSINLA(1) = NEWCAFA%VAREGG%PARAP%NROTEQ 
    IF (ZSINLA(1) >= 0.0_JPRB) THEN
       ZSINLA(2)  = NEWCAFA%VAREGG%PARAG%ROT%LON 
       ZSINLA(3)  = NEWCAFA%VAREGG%PARAG%ROT%LAT 
       ZSINLA(4)  = NEWCAFA%VAREGG%PARAG%SW%LON  
       ZSINLA(5)  = NEWCAFA%VAREGG%PARAG%SW%LAT  
       ZSINLA(6)  = NEWCAFA%VAREGG%PARAG%NE%LON  
       ZSINLA(7)  = NEWCAFA%VAREGG%PARAG%NE%LAT  
       ZSINLA(8)  = NEWCAFA%VAREGG%PARAG%REF%LON 
       ZSINLA(9)  = NEWCAFA%VAREGG%PARAG%REF%LAT 
       ZSINLA(10) = NEWCAFA%VAREGG%PARAP%ERPK    
       ZSINLA(11) = NEWCAFA%VAREGG%PARAP%NSOTRP  
       ZSINLA(12) = NEWCAFA%VAREGG%PARAP%NGIVO   
       ZSINLA(13) = NEWCAFA%EL%ONX               
       ZSINLA(14) = NEWCAFA%EL%ONY               
       ZSINLA(15) = NEWCAFA%VAREGG%PARAG%EDEL%ONX
       ZSINLA(16) = NEWCAFA%VAREGG%PARAG%EDEL%ONY
       ZSINLA(17) = NEWCAFA%EW%ONX               
       ZSINLA(18) = NEWCAFA%EW%ONY
    ELSE
       ZSINLA(2)  = NEWCAFA%VAREGG%PARAP%ERPK
       ZSINLA(3)  = NEWCAFA%VAREGG%PARAG%REF%LON
       ZSINLA(4)  = NEWCAFA%VAREGG%PARAG%REF%LAT
       ZSINLA(5)  = NEWCAFA%VAREGG%PARAG%CEN%LON
       ZSINLA(6)  = NEWCAFA%VAREGG%PARAG%CEN%LAT
       ZSINLA(7)  = NEWCAFA%VAREGG%PARAG%EDEL%ONX
       ZSINLA(8)  = NEWCAFA%VAREGG%PARAG%EDEL%ONY
       ZSINLA(9)  = NEWCAFA%EL%ONX
       ZSINLA(10) = NEWCAFA%EL%ONY
       ZSINLA(11) = NEWCAFA%EW%ONX
       ZSINLA(12) = NEWCAFA%EW%ONY
       ZSINLA(13) = NEWCAFA%VAREGG%PARAG%SW%LON
       ZSINLA(14) = NEWCAFA%VAREGG%PARAG%SW%LAT
       ZSINLA(15) = NEWCAFA%VAREGG%PARAG%NE%LON
       ZSINLA(16) = NEWCAFA%VAREGG%PARAG%NE%LAT
       ZSINLA(17) = 0.0_JPRB
       ZSINLA(18) = 0.0_JPRB
    ENDIF
    HYBA(0:) = NEWCAFA%HA%HYB(1:)  
    HYBB(0:) = NEWCAFA%HB%HYB(1:)      
    CALL FACADE(CNOM,(-1_JPIM*ABS(NEWCAFA%TRONC%NMSMAX)) , &
         NEWCAFA%VAREGG%PARAP%EBETA   , &
         ZCLOPO,ZSLOPO                , &
         NEWCAFA%VAREGG%PARAP%ZCODIL  , &
         NEWCAFA%TRONC%NSMAX          , &
         NEWCAFA%VAREGG%INDICES%NDGL  , &
         NEWCAFA%VAREGG%INDICES%NDLON , &
         INLOPA,INOZPA,ZSINLA         , &
         NEWCAFA%NLEV                 , &
         NEWCAFA%PREREF               , &
         HYBA                         , &
         HYBB                         , & 
         LLG)  
    CALL FAITOU(KREP,IUNOUF,TLDNOMM,TCNOMF,TCDSTTU,TLDERFA,TLDIMST,TKNIMES,NEWCAFA%NBDAFI,0_JPIM,CNOM)
    DEALLOCATE(ZSINLA)
    DEALLOCATE(INLOPA)
    DEALLOCATE(INOZPA) 
    DEALLOCATE(HYBA)
    DEALLOCATE(HYBB)    
    CALL FAUTIF(KREP,IUNOUF,TCDIDEN)
    IDATEF(1)  = NEWCAFA%DATEC%AA  
    IDATEF(2)  = NEWCAFA%DATEC%MM  
    IDATEF(3)  = NEWCAFA%DATEC%JJ  
    IDATEF(4)  = NEWCAFA%DATEC%HH    
    IDATEF(5)  = NEWCAFA%DATEC%MN  
    IDATEF(6)  = NEWCAFA%DATEC%IUE 
    IDATEF(7)  = NEWCAFA%DATEC%CE1 
    IDATEF(8)  = NEWCAFA%DATEC%CE2 
    IDATEF(9)  = NEWCAFA%DATEC%CE3 
    IDATEF(10) = NEWCAFA%DATEC%VMC1
    IDATEF(11) = NEWCAFA%DATEC%VMC2
    CALL FANDAR(KREP, IUNOUF, IDATEF)
    LFERM=.NOT.FRMFA(IUNOUF,.NOT.TLFERM,TCDSTTU)
    IF (LFERM.NEQV.TLFERM) THEN
       KREP = -1_JPIM
       WRITE(*,*) "Probleme de fermeture par FAIRME"
       WRITE(*,*) "Arret sur erreur a votre charge"
    END IF
  END SUBROUTINE CREATE_FA_CAD

  SUBROUTINE DATA_FA_CAD(IREP, IUNINF, CINF, DACAFA, LFERM, LDNOMM, CDSTTU, LDERFA, LDIMST, KNIMES, KNBARP, MJPLAT, MLEV )
    TYPE(FACAD), INTENT(OUT)                                 :: DACAFA
    INTEGER(KIND=JPIM), INTENT(IN)                           :: IUNINF
    CHARACTER(LEN=*), INTENT(IN)                             :: CINF
    INTEGER(KIND=JPIM), INTENT(OUT)                          :: IREP
    INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL                 :: KNIMES, KNBARP, MJPLAT, MLEV
    LOGICAL, INTENT(IN), OPTIONAL                            :: LDNOMM, LDERFA, LDIMST
    LOGICAL, INTENT(INOUT), OPTIONAL                         :: LFERM
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL                   :: CDSTTU

    INTEGER(KIND=JPIM)                             :: TKNIMES, TKNBARP, TMJPLAT, TMLEV, IREPI
    LOGICAL                                        :: TLDNOMM, TLDERFA, TLDIMST, TLFERM
    CHARACTER(LEN=LENNF)                           :: TCDSTTU, CNOM, CNOM0 = CCADS
    REAL(KIND=JPRB)                                :: ZCLOPO, ZSLOPO
    LOGICAL                                        :: LLG                                                       
    REAL(KIND=JPRB), DIMENSION(:), ALLOCATABLE     :: HYBA, HYBB, ZSINLA
    INTEGER(KIND=JPIM), DIMENSION(:), ALLOCATABLE  :: INLOPA, INOZPA
    INTEGER(KIND=JPIM), DIMENSION(LENDD)           :: IDATEF
    INTEGER(KIND=JPIM)                             :: I, DUM1, DUM2, DUM3, DUM4
    INTEGER(KIND=JPIM),SAVE                        :: COMPT=OFCAS

    CNOM=TRIM(CNOM0) // ACHAR(COMPT) 
    COMPT = COMPT+1_JPIM

    PRINT *, CNOM

    IF (PRESENT(MLEV)) THEN
       TMLEV = MLEV
    ELSE
       TMLEV = MXLEV
    END IF

    IF (PRESENT(LFERM)) THEN    ! true or default => file close after call data_fa_cad
       TLFERM  = LFERM          ! false           => file open  after call data_fa_cad
    ELSE
       TLFERM  = .TRUE.
    END IF

    IF (PRESENT(MJPLAT)) THEN
       TMJPLAT = MJPLAT
    ELSE
       TMJPLAT = MXLAT
    END IF

    IF (PRESENT(KNIMES)) THEN
       TKNIMES = KNIMES
    ELSE
       TKNIMES = 0_JPIM
    END IF

    IF (PRESENT(KNBARP)) THEN
       TKNBARP = KNBARP
    ELSE
       TKNBARP = MXLEV
    END IF

    IF (PRESENT(LDNOMM)) THEN
       TLDNOMM = LDNOMM
    ELSE
       TLDNOMM = .TRUE.
    END IF

    IF (PRESENT(LDERFA)) THEN
       TLDERFA = LDERFA
    ELSE
       TLDERFA = .TRUE.
    END IF

    IF (PRESENT(LDIMST)) THEN
       TLDIMST = LDIMST
    ELSE
       TLDIMST = .TRUE.
    END IF

    IF (PRESENT(CDSTTU)) THEN
       TCDSTTU = TRIM(CDSTTU)
    ELSE
       TCDSTTU = CUNKW 
    END IF
    DACAFA%CNOMF = CINF 
    IREP = 0_JPIM
    CALL FAITOU(IREPI,IUNINF,TLDNOMM,DACAFA%CNOMF,TCDSTTU,TLDERFA,TLDIMST,TKNIMES,TKNBARP,DACAFA%NBDAFI,CNOM)
    IREP  = IREP - ABS(IREPI)
    DACAFA%NBDAFI = DACAFA%NBDAFI - 7_JPIM
    CALL LFIMST(IREPI,IUNINF,.FALSE.)
    IREP  = IREP - ABS(IREPI)
    ALLOCATE(ZSINLA((1_JPIM+TMJPLAT)/2_JPIM))
    ALLOCATE(INLOPA((1_JPIM+TMJPLAT)/2_JPIM))
    ALLOCATE(INOZPA(MXIND))
    ALLOCATE(HYBA(0_JPIM:TMLEV))
    ALLOCATE(HYBB(0_JPIM:TMLEV))
    CALL FACIES(CNOM,DACAFA%TRONC%NMSMAX  , &
         DACAFA%VAREGG%PARAP%EBETA         , &
         ZCLOPO,ZSLOPO                     , &
         DACAFA%VAREGG%PARAP%ZCODIL        , &
         DACAFA%TRONC%NSMAX                , &
         DACAFA%VAREGG%INDICES%NDGL        , &
         DACAFA%VAREGG%INDICES%NDLON       , &
         INLOPA,INOZPA,ZSINLA              , &
         DACAFA%NLEV                       , &
         DACAFA%PREREF                     , &
         HYBA                              , &
         HYBB                              , & 
         LLG) 

    IF (DACAFA%TRONC%NMSMAX <= 0) THEN
       DACAFA%TRONC%NMSMAX=ABS(DACAFA%TRONC%NMSMAX)
    ELSE
       WRITE(*,*) "Pas un fichier Aladin !!!"
       !IREP = IREP - 1_JPIM    
    END IF 
    ALLOCATE(DACAFA%HA%HYB(DACAFA%NLEV+1_JPIM))
    ALLOCATE(DACAFA%HB%HYB(DACAFA%NLEV+1_JPIM))
    DACAFA%HA%HYB(1_JPIM:DACAFA%NLEV+1_JPIM) = HYBA(0_JPIM:DACAFA%NLEV)
    DACAFA%HB%HYB(1_JPIM:DACAFA%NLEV+1_JPIM) = HYBB(0_JPIM:DACAFA%NLEV)
    DEALLOCATE(HYBA)
    DEALLOCATE(HYBB) 
    DACAFA%MS                    = INLOPA(1)
    DACAFA%KDOM                  = INLOPA(2)
    DACAFA%VAREGG%INDICES%NDLUN  = INLOPA(3) 
    DACAFA%VAREGG%INDICES%NDLUX  = INLOPA(4)
    DACAFA%VAREGG%INDICES%NDGUN  = INLOPA(5)
    DACAFA%VAREGG%INDICES%NDGUX  = INLOPA(6)
    DACAFA%VAREGG%INDICES%NBZONL = INLOPA(7)
    DACAFA%VAREGG%INDICES%NBZONG = INLOPA(8)
    DACAFA%VAREGG%PARAP%NROTEQ   = INT(ZSINLA(1),JPIM)
    IF (ZSINLA(1) >= 0.0_JPRB) THEN
       DACAFA%VAREGG%PARAG%ROT%LON  = ZSINLA(2)
       DACAFA%VAREGG%PARAG%ROT%LAT  = ZSINLA(3)
       DACAFA%VAREGG%PARAG%SW%LON   = ZSINLA(4)
       DACAFA%VAREGG%PARAG%SW%LAT   = ZSINLA(5)
       DACAFA%VAREGG%PARAG%NE%LON   = ZSINLA(6)
       DACAFA%VAREGG%PARAG%NE%LAT   = ZSINLA(7)
       DACAFA%VAREGG%PARAG%REF%LON  = ZSINLA(8)
       DACAFA%VAREGG%PARAG%REF%LAT  = ZSINLA(9)
       DACAFA%VAREGG%PARAP%ERPK     = ZSINLA(10)
       DACAFA%VAREGG%PARAP%NSOTRP   = INT(ZSINLA(11),JPIM)
       DACAFA%VAREGG%PARAP%NGIVO    = INT(ZSINLA(12),JPIM)
       DACAFA%EL%ONX                = ZSINLA(13)
       DACAFA%EL%ONY                = ZSINLA(14)
       DACAFA%VAREGG%PARAG%EDEL%ONX = ZSINLA(15)
       DACAFA%VAREGG%PARAG%EDEL%ONY = ZSINLA(16)  
       DACAFA%EW%ONX                = ZSINLA(17)
       DACAFA%EW%ONY                = ZSINLA(18)
       DACAFA%VAREGG%PARAG%CEN%LON  = -999._JPRB
       DACAFA%VAREGG%PARAG%CEN%LAT  = -999._JPRB
    ELSE
       DACAFA%VAREGG%PARAG%ROT%LON  = 0.0_JPRB
       DACAFA%VAREGG%PARAG%ROT%LAT  = 0.0_JPRB
       DACAFA%VAREGG%PARAG%SW%LON   = ZSINLA(13)
       DACAFA%VAREGG%PARAG%SW%LAT   = ZSINLA(14)
       DACAFA%VAREGG%PARAG%NE%LON   = ZSINLA(15)
       DACAFA%VAREGG%PARAG%NE%LAT   = ZSINLA(16)
       DACAFA%VAREGG%PARAG%REF%LON  = ZSINLA(3)
       DACAFA%VAREGG%PARAG%REF%LAT  = ZSINLA(4)
       DACAFA%VAREGG%PARAP%ERPK     = ZSINLA(2)
       DACAFA%VAREGG%PARAP%NSOTRP   = 0_JPIM
       DACAFA%VAREGG%PARAP%NGIVO    = 0_JPIM
       DACAFA%EL%ONX                = ZSINLA(9)
       DACAFA%EL%ONY                = ZSINLA(10)
       DACAFA%VAREGG%PARAG%EDEL%ONX = ZSINLA(7)
       DACAFA%VAREGG%PARAG%EDEL%ONY = ZSINLA(8)  
       DACAFA%EW%ONX                = ZSINLA(11)
       DACAFA%EW%ONY                = ZSINLA(12)
       DACAFA%VAREGG%PARAG%CEN%LON  = ZSINLA(5)
       DACAFA%VAREGG%PARAG%CEN%LAT  = ZSINLA(6)
    ENDIF
    DEALLOCATE(ZSINLA)
    DEALLOCATE(INLOPA)
    DEALLOCATE(INOZPA) 
    CALL FADIES(IREPI,IUNINF,IDATEF)
    IREP  = IREP - ABS(IREPI)
    DACAFA%DATEC%AA   = IDATEF(1)
    DACAFA%DATEC%MM   = IDATEF(2)
    DACAFA%DATEC%JJ   = IDATEF(3)
    DACAFA%DATEC%HH   = IDATEF(4)      
    DACAFA%DATEC%MN   = IDATEF(5)
    DACAFA%DATEC%IUE  = IDATEF(6)
    DACAFA%DATEC%CE1  = IDATEF(7)
    DACAFA%DATEC%CE2  = IDATEF(8)
    DACAFA%DATEC%CE3  = IDATEF(9)
    DACAFA%DATEC%VMC1 = IDATEF(10)
    DACAFA%DATEC%VMC2 = IDATEF(11)
    CALL FALSIF(IREPI,IUNINF,DACAFA%CDIDEN)
    IREP  = IREP - ABS(IREPI)
    ALLOCATE ( DACAFA%CHAMP(DACAFA%NBDAFI) )
    DO I = 1_JPIM, DACAFA%NBDAFI
       CALL LFICAS(IREPI,IUNINF,DACAFA%CHAMP(I)%NOMCH,DACAFA%CHAMP(I)%TAILLE,DACAFA%CHAMP(I)%POSITION,.TRUE.)
       IREP  = IREP - ABS(IREPI)
       CALL FANION(IREPI,IUNINF,DACAFA%CHAMP(I)%NOMCH(1_JPIM:4),0_JPIM,DACAFA%CHAMP(I)%NOMCH(5:LENCH),LLG, &
            DACAFA%CHAMP(I)%SPECTRAL,DUM1,DUM2,DUM3,DUM4)
            IREP  = IREP - ABS(IREPI)
    END DO
    LFERM=.NOT.FRMFA(IUNINF,.NOT.TLFERM,TCDSTTU)
    IF (LFERM.NEQV.TLFERM) THEN
       IREP = IREP - 1_JPIM
       WRITE(*,*) "Probleme de fermeture par FAIRME"
       WRITE(*,*) "Arret sur erreur a votre charge"
    END IF
  END SUBROUTINE DATA_FA_CAD

  LOGICAL FUNCTION FRMFA(IUNINF,LF,CDSTTU)
    INTEGER(KIND=JPIM), INTENT(IN)                           :: IUNINF
    LOGICAL, INTENT(IN)                                      :: LF
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL                   :: CDSTTU

    INTEGER(KIND=JPIM)                             :: IREP
    CHARACTER(LEN=LENNF)                           :: TCDSTTU

    IF (PRESENT(CDSTTU)) THEN
       TCDSTTU = TRIM(CDSTTU)
    ELSE
       TCDSTTU = CUNKW 
    END IF
    IREP = 0_JPIM
    IF (.NOT.LF) THEN
       CALL FANERG(2_JPIM)
       CALL FAIRME(IREP,IUNINF,TCDSTTU)
       CALL FANERG(1_JPIM)
    END IF
    IF (IREP < 0_JPIM) THEN
       FRMFA = .NOT.LF
    ELSE
       FRMFA = LF
    END IF
  END FUNCTION FRMFA


  SUBROUTINE PRINT_DATA_FA( DACAFA, UNLL, NFILE )
    TYPE(FACAD), INTENT(IN)                                  :: DACAFA
    CHARACTER(LEN=1_JPIM), OPTIONAL, INTENT(IN)              :: UNLL
    CHARACTER(LEN=LENNF), OPTIONAL, INTENT(IN)               :: NFILE

    INTEGER(KIND=JPIM)                             :: I, OU
    REAL(KIND=JPRB)                                :: RTD2
    CHARACTER(LEN=LENNF)                           :: A ,B, C
    CHARACTER(LEN=1_JPIM)                          :: DUNLL
    CHARACTER(LEN=3_JPIM)                          :: UNITE

    IF (PRESENT(UNLL)) THEN
       DUNLL = UNLL
    ELSE
       DUNLL = CDEGR
    ENDIF
    SELECT CASE(DUNLL)
    CASE (CRADN)
       RTD2  = 1.0_JPRB
       UNITE = CRAD3
    CASE (CDEGR)
       RTD2  = 180.0_JPRB/FPI()
       UNITE = CDEG3
    CASE (CGRAD)
       RTD2  = 200.0_JPRB/FPI()
       UNITE = CGRD3
    CASE DEFAULT
       WRITE(*,*) "ERROR in PRINT_DATA_FA function : UNIT PARAMETER, UN, is 'G' or 'D' (default) or 'R'"
       STOP
    END SELECT
    OU = 6_JPIM
    IF (PRESENT(NFILE)) THEN
       OU=FREE_FILEID(OU+1)
       OPEN(OU,FILE=NFILE,FORM=CFORM)
    END IF
    A='(1X,A16,4X,I8,4X,I10,4X,L4)' 
    B='(1X,F18.16,A10,I2,A4,F18.16)'
    C='(1X,A55,F19.15)'
    WRITE(OU,*) '*******************************************************'                            
    WRITE(OU,*) '*******************************************************'                            
    WRITE(OU,*) '         INFO CADRE FICHIER : ', DACAFA%CNOMF
    WRITE(OU,*) '*******************************************************'
    WRITE(OU,*) '*******************************************************'                            
    WRITE(OU,*) '                                                       '  
    WRITE(OU,*) '                                                       ' 
    WRITE(OU,*) '*******************************************************'                            
    WRITE(OU,*) '*      PARAMETRES de SORTIE de la procedure FACIES    *'
    WRITE(OU,*) '*******************************************************'
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '  1 - KTYPTR - Negative  Trunc              : NMSMAX : ', DACAFA%TRONC%NMSMAX
    WRITE(OU,C) '  2 - PSLAPO - Beta angle                   : EBETA  : ', RTD2*DACAFA%VAREGG%PARAP%EBETA
    WRITE(OU,*) '  3 - PCLOPO - Without meaning for LAM               : '
    WRITE(OU,*) '  4 - PSLOPO - Without meaning for LAM               : '
    WRITE(OU,C) '  5 - PCODIL - LMAP (true is 1,false is -1) : ZCODIL : ', DACAFA%VAREGG%PARAP%ZCODIL
    WRITE(OU,*) '  6 - KTRONC - Truncation                   : NSMAX  : ', DACAFA%TRONC%NSMAX
    WRITE(OU,*) '  7 - KNLATI - Points in y                  : NDGL   : ', DACAFA%VAREGG%INDICES%NDGL
    WRITE(OU,*) '  8 - KNXLON - Points in x                  : NDLON  : ', DACAFA%VAREGG%INDICES%NDLON
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '    - KNLOPA - Tableau de 8 valeurs                    '
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) '  9 -  ( 1)  - Packing param.               : MS     : ', DACAFA%MS
    WRITE(OU,*) ' 10 -  ( 2)  - Size of Domain               : KDOM   : ', DACAFA%KDOM
    WRITE(OU,*) ' 11 -  ( 3)  - First index in x             : NDLUN  : ', DACAFA%VAREGG%INDICES%NDLUN
    WRITE(OU,*) ' 12 -  ( 4)  - Last index in x              : NDLUX  : ', DACAFA%VAREGG%INDICES%NDLUX
    WRITE(OU,*) ' 13 -  ( 5)  - First index in y             : NDGUN  : ', DACAFA%VAREGG%INDICES%NDGUN
    WRITE(OU,*) ' 14 -  ( 6)  - Last index in y              : NDGUX  : ', DACAFA%VAREGG%INDICES%NDGUX
    WRITE(OU,*) ' 15 -  ( 7)  - Size/2 of I zone in x        : NBZONL : ', DACAFA%VAREGG%INDICES%NBZONL
    WRITE(OU,*) ' 16 -  ( 8)  - Size/2 of I zone in y        : NBZONG : ', DACAFA%VAREGG%INDICES%NBZONG
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '    - KNOZPA - Tableau sans interet; valeurs nulles    '
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '    - PSINLA - Tableau d appel a EGGX; 18 valeurs      '
    WRITE(OU,*) '       ( geographical Lat-Lon values in : ', UNITE,' ) '
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) ' 17 -  ( 1)  - EGGX parameter               : NROTEQ : ', DACAFA%VAREGG%PARAP%NROTEQ
    IF (DACAFA%VAREGG%PARAP%NROTEQ >= 0.0_JPRB) THEN
       WRITE(OU,C) ' 18 -  ( 2)  - EGGX parameter               : PLONR  : ', RTD2*DACAFA%VAREGG%PARAG%ROT%LON
       WRITE(OU,C) ' 19 -  ( 3)  - EGGX parameter               : PLATR  : ', RTD2*DACAFA%VAREGG%PARAG%ROT%LAT
       WRITE(OU,C) ' 20 -  ( 4)  - EGGX parameter               : ELON1  : ', RTD2*DACAFA%VAREGG%PARAG%SW%LON
       WRITE(OU,C) ' 21 -  ( 5)  - EGGX parameter               : ELAT1  : ', RTD2*DACAFA%VAREGG%PARAG%SW%LAT
       WRITE(OU,C) ' 22 -  ( 6)  - EGGX parameter               : ELON2  : ', RTD2*DACAFA%VAREGG%PARAG%NE%LON
       WRITE(OU,C) ' 23 -  ( 7)  - EGGX parameter               : ELAT2  : ', RTD2*DACAFA%VAREGG%PARAG%NE%LAT
       WRITE(OU,C) ' 24 -  ( 8)  - EGGX parameter               : ELON0  : ', RTD2*DACAFA%VAREGG%PARAG%REF%LON
       WRITE(OU,C) ' 25 -  ( 9)  - EGGX parameter               : ELAT0  : ', RTD2*DACAFA%VAREGG%PARAG%REF%LAT
       WRITE(OU,*) ' 26 -  (10)  - EGGX parameter               : ERPK   : ', DACAFA%VAREGG%PARAP%ERPK
       WRITE(OU,*) ' 27 -  (11)  - EGGX parameter               : NSOTRP : ', DACAFA%VAREGG%PARAP%NSOTRP
       WRITE(OU,*) ' 28 -  (12)  - EGGX parameter               : NGIVO  : ', DACAFA%VAREGG%PARAP%NGIVO
       WRITE(OU,*) ' 29 -  (13)  - EGGX parameter               : ELX    : ', DACAFA%EL%ONX
       WRITE(OU,*) ' 30 -  (14)  - EGGX parameter               : ELY    : ', DACAFA%EL%ONY
       WRITE(OU,*) ' 31 -  (15)  - EGGX parameter               : EDELX  : ', DACAFA%VAREGG%PARAG%EDEL%ONX
       WRITE(OU,*) ' 32 -  (16)  - EGGX parameter               : EDELY  : ', DACAFA%VAREGG%PARAG%EDEL%ONY
       WRITE(OU,*) ' 33 -  (17)  - EGGX parameter               : EXWN   : ', DACAFA%EW%ONX
       WRITE(OU,*) ' 34 -  (18)  - EGGX parameter               : EYWN   : ', DACAFA%EW%ONY
    ELSE
       WRITE(OU,C) ' 18 -  ( 2)  - EGGX parameter               : ERPK   : ', DACAFA%VAREGG%PARAP%ERPK
       WRITE(OU,C) ' 19 -  ( 3)  - EGGX parameter               : ELON0  : ', RTD2*DACAFA%VAREGG%PARAG%REF%LON
       WRITE(OU,C) ' 20 -  ( 4)  - EGGX parameter               : ELAT0  : ', RTD2*DACAFA%VAREGG%PARAG%REF%LAT
       WRITE(OU,C) ' 21 -  ( 5)  - EGGX parameter               : ELONC  : ', RTD2*DACAFA%VAREGG%PARAG%CEN%LON
       WRITE(OU,C) ' 22 -  ( 6)  - EGGX parameter               : ELATC  : ', RTD2*DACAFA%VAREGG%PARAG%CEN%LAT
       WRITE(OU,*) ' 23 -  ( 7)  - EGGX parameter               : EDELX  : ', DACAFA%VAREGG%PARAG%EDEL%ONX
       WRITE(OU,*) ' 24 -  ( 8)  - EGGX parameter               : EDELY  : ', DACAFA%VAREGG%PARAG%EDEL%ONY
       WRITE(OU,*) ' 25 -  ( 9)  - EGGX parameter               : ELX    : ', DACAFA%EL%ONX
       WRITE(OU,*) ' 26 -  (10)  - EGGX parameter               : ELY    : ', DACAFA%EL%ONY
       WRITE(OU,*) ' 27 -  (11)  - EGGX parameter               : EXWN   : ', DACAFA%EW%ONX
       WRITE(OU,*) ' 28 -  (12)  - EGGX parameter               : EYWN   : ', DACAFA%EW%ONY
       WRITE(OU,C) ' 29 -  (13)  - EGGX parameter               : ELON1  : ', RTD2*DACAFA%VAREGG%PARAG%SW%LON
       WRITE(OU,C) ' 30 -  (14)  - EGGX parameter               : ELAT1  : ', RTD2*DACAFA%VAREGG%PARAG%SW%LAT
       WRITE(OU,C) ' 31 -  (15)  - EGGX parameter               : ELON2  : ', RTD2*DACAFA%VAREGG%PARAG%NE%LON
       WRITE(OU,C) ' 32 -  (16)  - EGGX parameter               : ELAT2  : ', RTD2*DACAFA%VAREGG%PARAG%NE%LAT
    ENDIF
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) ' 35 - KNIVER - Nombre de niveaux                     : ', DACAFA%NLEV
    WRITE(OU,*) ' 36 - PREFER - Pression de reference                 : ', DACAFA%PREREF
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) ' 38 - PAHYBR - Tableau A des coordonnees hybrides      '
    WRITE(OU,*) '-------------------------------------------------------'
    DO i=1_JPIM,DACAFA%NLEV
       WRITE(OU,B) DACAFA%HA%HYB(i),' <- Level ',i,' -> ',DACAFA%HA%HYB(i+1_JPIM)
    END DO
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) ' 39 - PBHYBR - Tableau B des coordonnees hybrides      '
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) '-------------------------------------------------------'
    DO i=1_JPIM,DACAFA%NLEV 
       WRITE(OU,B) DACAFA%HB%HYB(i),' <- Level ',i,' -> ',DACAFA%HB%HYB(i+1_JPIM)
    END DO
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '*******************************************************'
    WRITE(OU,*) '*      PARAMETRES de SORTIE de la procedure FADIES    *'
    WRITE(OU,*) '*******************************************************'
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '    - KDATEF - Tableau date                            '
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) '101 -  ( 1)  - Annee    ( du reseau de depart )      : ', DACAFA%DATEC%AA
    WRITE(OU,*) '102 -  ( 2)  - Mois     ( du reseau de depart )      : ', DACAFA%DATEC%MM
    WRITE(OU,*) '103 -  ( 3)  - Jour     ( du reseau de depart )      : ', DACAFA%DATEC%JJ
    WRITE(OU,*) '104 -  ( 4)  - Heure    ( du reseau de depart )      : ', DACAFA%DATEC%HH
    WRITE(OU,*) '105 -  ( 5)  - Minute   ( du reseau de depart )      : ', DACAFA%DATEC%MN
    WRITE(OU,*) '106 -  ( 6)  - Indicateur d unite d echeance         : ', DACAFA%DATEC%IUE
    WRITE(OU,*) '107 -  ( 7)  - Caracteristiques echeance             : ', DACAFA%DATEC%CE1
    WRITE(OU,*) '108 -  ( 8)  - Caracteristiques echeance             : ', DACAFA%DATEC%CE2
    WRITE(OU,*) '109 -  ( 9)  - Caracteristiques echeance             : ', DACAFA%DATEC%CE3
    WRITE(OU,*) '110 -  (10)  - Valeur pour les moyennes ou cumuls    : ', DACAFA%DATEC%VMC1
    WRITE(OU,*) '111 -  (11)  - Valeur pour les moyennes ou cumuls    : ', DACAFA%DATEC%VMC2
    WRITE(OU,*) '-------------------------------------------------------'
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '*******************************************************'
    WRITE(OU,*) '*      PARAMETRES de SORTIE de la procedure FALSIF    *'
    WRITE(OU,*) '*******************************************************'
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '201 - CDIDEN - Identificateur                        : ', DACAFA%CDIDEN
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '*******************************************************'
    WRITE(OU,*) '*      PARAMETRES de SORTIE de la procedure LFICAS    *'
    WRITE(OU,*) '*******************************************************'
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) '301 - Nombre de Champs de donnees                    : ', DACAFA%NBDAFI
    WRITE(OU,*) '                                                       '
    WRITE(OU,*) ' Champs presents :    Taille :    Position :    Spec : '
    WRITE(OU,*) '-------------------------------------------------------'
    DO i = 1_JPIM, DACAFA%NBDAFI 
       WRITE(OU,A) DACAFA%CHAMP(i)%NOMCH,DACAFA%CHAMP(i)%TAILLE,DACAFA%CHAMP(i)%POSITION,DACAFA%CHAMP(i)%SPECTRAL
    END DO
    WRITE(OU,*) '-------------------------------------------------------'
    IF (PRESENT(NFILE)) THEN
       CLOSE(OU)
    END IF
  END SUBROUTINE PRINT_DATA_FA
END MODULE CADRE_FA
