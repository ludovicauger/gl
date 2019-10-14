SUBROUTINE CAPITO( KUNIT )
!****----------------------------------------------------------------
!****  CAPITO : Impressions d'informations sur les observations
!****  ------    (called by CAMELO)
!****----------------------------------------------------------------

!  Argument d'entree :
!  -----------------
!    KUNIT  : unite logique du fichier pour les impressions

!  Modifications :
!  -------------
!   FT 01/01 suppression logiques sur observations
!   O.Spaniel  : 03-04-15 cleaning a same named entity from modules
!   M.Hamrud   : 03-10-01 CY28 Cleaning
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   K. Yessad (July 2014): Move some variables.
!--------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMANCS  , ONLY : RMDI
USE PARDIMO  , ONLY : JPNOTP   ,JPXSOBT  ,JPXVAR   ,JPXAREA
USE YOMDIMO  , ONLY : NOBTOTG  ,NOBTOT   ,NMXSOBT  ,NMXAREA  ,&
 & NMXSET   ,NMXLEN   ,NOBNTV  
USE YOMCST   , ONLY : RG
USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
USE YOMOBA   , ONLY : MNBOTPG
USE YOMRIP0  , ONLY : NINDAT   ,NSSSSS
USE QAETEO   , ONLY : ECTERO, JPEOTO   
USE QAIMPO   , ONLY : CLNOM, CLTYPO, CLUNIT
USE VARNO_MODULE, ONLY : NVNUMAX, VARNO
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : MYPROC   ,NPRCIDS  ,NPROC
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KUNIT

INTEGER(KIND=JPIM) :: IAN, IHEURE, IJOUR, IMINUT, IMOIS, JJ, JOBSTYP, JVARNO
INTEGER(KIND=JPIM) :: JROC, IERR, IBUFS(2), IBUFR(2), ITNBO(2,NPROC)
REAL(KIND=JPRB) :: ZVAL(JPEOTO)
CHARACTER (LEN=14) :: CLVAL(JPEOTO), CLN
CHARACTER (LEN=200) :: CLFORM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CAPITO',0,ZHOOK_HANDLE)

IF (MYPROC == 1) THEN ! impression
  IAN    = NINDAT / 10000
  IMOIS  = MOD( NINDAT/100 , 100 )
  IJOUR  = MOD( NINDAT , 100 )
  IHEURE = NSSSSS / 3600
  IMINUT = ( NSSSSS - IHEURE*3600 ) / 60
   
  CLFORM = "(/,6X,67('*'),/,6X,'*   LECTURE DU FICHIER D''OBSERVATIONS DU ',"// &
   & "I2,'/',I2,'/',I4,' A ',I2,'H',I2,' UTC   *',/,6X,67('*'),/)"
  WRITE (KUNIT,CLFORM) IJOUR,IMOIS,IAN,IHEURE,IMINUT
  WRITE (KUNIT,"(' Nombre d''obs. lues ')")
  DO JOBSTYP = 1, JPNOTP
    IF ( MNBOTPG(JOBSTYP) > 0 ) WRITE (KUNIT,*) CLTYPO(JOBSTYP),MNBOTPG(JOBSTYP)
  ENDDO
  CLFORM = "(/,' Nombre maximum de types d''observations',30x,'NMXOTP   ',I10,7x,'JPNOTP   ',I10)"
  WRITE (KUNIT,CLFORM) NMXOTP,JPNOTP
  CLFORM = "(' Nombre maximum de sous-types d''observations',25x,'NMXSOBT  ',I10,7x,'JPXSOBT  ',I10)"
  WRITE (KUNIT,CLFORM) NMXSOBT,JPXSOBT
  CLFORM = "(' Nombre maximum de variables',41x,'NMXVAR   ',I10,7x,'JPXVAR   ',I10)"
  WRITE (KUNIT,CLFORM) NMXVAR,JPXVAR
  CLFORM = "(' Nombre maximum de zones',45x,'NMXAREA  ',I10,7x,'JPXAREA  ',I10)"
  WRITE (KUNIT,CLFORM) NMXAREA,JPXAREA
  WRITE (KUNIT,"(' Nombre maximum de paquets d''observations',28x,'NMXSET  ',I10)") NMXSET
  WRITE (KUNIT,"(' Longueur maximale d''un paquet d''observations',24x,'NMXLEN   ',I10)") NMXLEN
ENDIF
  
IF (MYPROC /= 1) THEN ! envoi resultat local au processeur 1 (KDEST)
  IBUFS(1) = NOBTOT
  IBUFS(2) = NOBNTV
  CALL MPL_SEND(IBUFS(:),KDEST=NPRCIDS(1),KTAG=MYPROC,CDSTRING='CAPITO',KERROR=IERR)
  IF (IERR < 0) CALL ABOR1(' CAPITO pb envoi NOB*')
ELSE ! regroupement resultat 
  WRITE (KUNIT,"(/,' Nombre global d''observations',40x,'NOBTOTG  ',I10)") NOBTOTG
  ITNBO(1,1) = NOBTOT
  ITNBO(2,1) = NOBNTV
  DO JROC = 2 , NPROC
    CALL MPL_RECV(IBUFR(:),KSOURCE=NPRCIDS(JROC),KTAG=JROC,CDSTRING='CAPITO')
    ITNBO(1,JROC) = IBUFR(1)
    ITNBO(2,JROC) = IBUFR(2)
  ENDDO
  WRITE (KUNIT,'("Nombre effectif d''observations (NOBTOT)")') 
  WRITE (KUNIT,*) ITNBO(1,:)
  WRITE (KUNIT,'("Nombre effectif d''observations non TOVS/SCATT (NOBNTV)")')
  WRITE (KUNIT,*) ITNBO(2,:)
ENDIF

IF (MYPROC == 1) THEN ! impressions
  WRITE (KUNIT,"(//,38X,53('*'),/,38X,'*   ECARTS-TYPES D''ERREURS ', &
    & 'D''OBSERVATION UTILISES   *',/,38X,53('*'),//)")
  WRITE (KUNIT,"(I2,' sous-types d''observation')") JPEOTO
  WRITE (KUNIT,"(' niveaux pression        en hPa',/)")

  WRITE (CLN,"(I1,'A14')") JPEOTO
  CLFORM = "(A32,'(',A10,')',2x,"//TRIM(CLN)//")"
  DO JOBSTYP = 1, JPNOTP
    IF ( MNBOTPG(JOBSTYP) > 0 ) THEN
      WRITE (KUNIT,*) "===== ",CLTYPO(JOBSTYP)
      DO JVARNO = 1, NVNUMAX
        IF ((JVARNO/=VARNO%Q).AND.(ANY(ECTERO(JOBSTYP,:,JVARNO,1)/= RMDI))) THEN
           ZVAL =  ECTERO(JOBSTYP,:,JVARNO,1)
           DO JJ = 1, JPEOTO
             CLVAL(JJ)='     ----     '
             IF (ZVAL(JJ) /= RMDI) THEN
               IF (JVARNO == VARNO%Z) ZVAL(JJ)=ZVAL(JJ)/RG
               WRITE(CLVAL(JJ),'(F14.6)') ZVAL(JJ)
             ENDIF
           ENDDO
           WRITE(NULOUT,CLFORM) CLNOM(JVARNO),CLUNIT(JVARNO),CLVAL
        ENDIF
      ENDDO
    ENDIF
  ENDDO

ENDIF ! IF (MYPROC == 1)

IF (LHOOK) CALL DR_HOOK('CAPITO',1,ZHOOK_HANDLE)
END SUBROUTINE CAPITO


