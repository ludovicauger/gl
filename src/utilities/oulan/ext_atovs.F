       SUBROUTINE EXT_ATOVS(KNBMESS,KNBMECR,CDTYPM,KNBWAG,
     &                     PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------
!  25/08/1999 : D. puech
! Entrees :
!   KNBMESS 
!   CDTYPM
!   KNBWAG
!   PLATN, PLATS, PLONO, PLONZ
! Sorties
!   KNBMECR
!   KNBWAG
!   KPLEIN
! Remarques 
!   pas de flag qualite IRFL=11111
! Modifications
!-----------------------------------------------------------------------
!  auteur de revision : F. Guillaume
!  date de revision   : 17/03/2008
!  objet              : formats explicites d'ecriture dans OBSOUL
!                       pour mise en conofmite SOPRANO.
!=======================================================================
      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"

      PARAMETER ( JP_NBX_PAR = 50  )

! entrees
      CHARACTER  CDTYPM           * 10
! locales lecture Bdm
      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(5,KNBMESS)     * 80
      CHARACTER  CL_AUTORISATION  * 30 , CL_NULL                   *  5
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(250,KNBMESS),I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(250,KNBMESS)
      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON
! locales traitement
      CHARACTER*12  CLLAT, CLLON
      CHARACTER  CLINDIC*12,CLSATOUT(10)*3,CLNBSATOUT(10)*6
      INTEGER IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR),INBSATOUT(10)
      INTEGER ISTCLC(30,0:3),ISTLSQ(30,0:3),ISTNUM(30)
      INTEGER ICODCN(0:63),ICODMI(0:3),INCQ(0:3)
      INTEGER ITNIV(4),ITARCH(3)
      REAL ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)
      REAL ZTVIR(5),ZPTVIR(5)

! ----------------------------------------------------------------------
! code pour realiser des sorties formatees  OBSOUL (SOPRANO)

      character entete * 84, wagon_prov * 34
      character wagon  * 34, fmt_final * 117
! ----------------------------------------------------------------------


! initialisations
      DATA ZPTVIR / 1000., 500., 200., 100., 40. /
      DATA ITNIV / 4, 6, 9, 11 /

#include "oulan_yombitu.h"

! ----------------------------------------------------------------------
! code pour realiser des sorties formatees  OBSOUL (SOPRANO)

      entete = "(I4,1X,I2,1X,I9,1X,F9.5,1X,F10.5,1X,A12,1X,I8,1X,I6,1X"
      entete = trim(adjustl(entete)) // ",ES12.5,1X,I5,1X,I7,1X,I7,1X,"
      wagon_prov = "(I5,'(1X,I3,1X,3(ES12.5,1X),I11)')"                       
! ----------------------------------------------------------------------

      KNBMECR           = 0
      KPLEIN            = 0

! transformation code bdm -> cmafoc sous reserve ????
      INCQ(0)           = 0    ! correct
      INCQ(1)           = 2    ! probablement incorrect
      INCQ(2)           = 3    ! incorrect
      INCQ(3)           = 1    ! probablement correct

      CL_NULL  = 'NULL'//CHAR(0)

      IRETOVS           = 0
      IPBSC1            = 0
      IPBSC2            = 0
      IPBLALO           = 0
      IPBCOUV           = 0

      ICODCN            = 0
      ICODCN(32)        = 1
      ICODCN(16)        = 2
      ICODCN( 8)        = 3

      ICODMI            = 0
      ICODMI( 1)        = 1

      IZERO             = 0
      ICQUN             = 1

      DO J1=1,30
        ISTNUM(J1)      = 0
        DO J2=0,3
          ISTCLC(J1,J2) = 0
          ISTLSQ(J1,J2) = 0
        ENDDO
      ENDDO

      INUMST = 0

      DO J=1,10
        CLNBSATOUT(J) = '      '
        CLSATOUT(J)   = '   '
        INBSATOUT(J)  = 0
      ENDDO

      I_NB_SAT_OUT = 0

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

      CL_TYPE_MESS( 1:10) = CDTYPM
      CL_TYPE_MESS(11:20) = '          '
      CL_VERS_MESS        = '%                   '
      CL_MIN_DATE         = CDATDEB(2)
      CL_MAX_DATE         = CDATFIN(2)
      CL_AUTORISATION     = 'OPER                          '
      CL_LAST_ARRIVED     = 'Y'
      CL_LISTE_STAT(1)    = 'NULL'
      CL_LISTE_PARAM(1)   = 'NULL           '

      I_PAS_DE_TPS        = 0
      I_NB_PARAM          = 0
      I_TYPE_SORTIE       = 3
      I_NBRE_STAT         = 0
      I_NB_MESS           = KNBMESS

      DL_MIN_LAT          = PLATS
      DL_MAX_LAT          = PLATN
      DL_MIN_LON          = PLONO
      DL_MAX_LON          = PLONE

      CL_DONNEES          = ' '
      Z_DONNEES           = RABSI
      I_CQ_BDM            = NABSI

!-----------------------------------------------------------------------

!  Extraction
!  ----------

 100  CONTINUE

      PRINT *,' '
      PRINT *,' Extraction des atovs type ',CDTYPM
      PRINT *,' '

      CALL RDLLTDOMAINDECOD( CL_TYPE_MESS , CL_VERS_MESS , CL_MIN_DATE ,
     &                       CL_MAX_DATE , CL_AUTORISATION ,
     &                       CL_LAST_ARRIVED , I_PAS_DE_TPS ,
     &                       CL_NULL , I_NB_PARAM , Z_DONNEES ,
     &                       CL_DONNEES , CL_NULL , I_TYPE_SORTIE ,
     &                       I_NB_MESS , DL_MIN_LAT , DL_MAX_LAT ,
     &                       DL_MIN_LON , DL_MAX_LON , CL_NULL ,
     &                       I_NBRE_STAT , I_CODE_RETOUR_EXT )

      PRINT *,' '
      PRINT *,' '
      PRINT *,' Fin de l''extraction '
      PRINT *,' '

         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.
     &        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,
     S             ' I_CODE_RETOUR_EXT = ',I2,/)
            GOTO 300
         ENDIF

      IF ( I_NB_MESS.EQ.KNBMESS ) KPLEIN = I_NB_MESS
      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

 200  CONTINUE

! definition du type d'archivage
      IF ( LMOD1C ) THEN  ! defaut = sans eclatement
	IBLA=0
        ITARCH(1)=0        ! hirs
        ITARCH(2)=0        ! amsua
        ITARCH(3)=0        ! amsub
	IF ( LHIRSA ) THEN
	  IBLA=IBLA+1
	  ITARCH(1)=IBLA
	ENDIF
	IF ( LAMSUA ) THEN
	  IBLA=IBLA+1
	  ITARCH(2)=IBLA
        ENDIF
!	IF ( LAMSUB ) IBLA=IBLA+1;ITARCH(3)=IBLA;ENDIF
      ELSE   ! defaut
        IBLA=1        
        ITARCH(1)=1        ! hirs
        ITARCH(2)=1        ! amsua
!       ITARCH(3)=1        ! amsub
      ENDIF

      I_NB_NESDIS    = 0
      I_NB_LANNION   = 0
      I_NB_AUTRE     = 0
      I_NB_NESDIS_P  = 0
      I_NB_LANNION_P = 0
      I_NB_AUTRE_P   = 0

      BOUCLE_MESSAGE: DO JO=1,I_NB_MESS
        IF ( LCUTOFF .AND. 
     &       CL_DONNEES(1,JO)(1:14).GT.CDATFIN(4) ) CYCLE BOUCLE_MESSAGE
        IF ( CL_DONNEES(3,JO)(1:2).EQ.'KW' ) THEN
          I_NB_NESDIS  = I_NB_NESDIS + 1
        ELSE IF ( CL_DONNEES(3,JO)(1:2).EQ.'LF' ) THEN
          I_NB_LANNION = I_NB_LANNION + 1
        ELSE
          I_NB_AUTRE   = I_NB_AUTRE + 1
        ENDIF

!  Selection en fonction du producteur

      IF (  ( CL_DONNEES(3,JO)(1:2).EQ.'KW' .AND. .NOT.L_ATOVS_NESDIS  ) 
     & .OR. ( CL_DONNEES(3,JO)(1:2).EQ.'LF' .AND. .NOT.L_ATOVS_LANNION )
     &   ) CYCLE BOUCLE_MESSAGE

        IRLN    = NABSO
        IOTP    = NABSO
        IOCH    = NABSO
        ZLAT    = RABSO
        ZLON    = RABSO
        IDAT    = NABSO
        IETM    = NABSO
        ZALT    = RABSO
        INLV    = NABSO
        IRFL    = 11111
        ISTD    = 0
        CLINDIC = " '        ' "
        CLLAT   = '            '
        CLLON   = '            '
        ILSAUTE = 0

        DO JA=1,JP_NBX_PAR
          IVNM(JA) = NABSO
          ZPOB(JA) = RABSO
          ZPRL(JA) = RABSO
          ZVAR(JA) = RABSO
          IFLG(JA) = NABSO
        ENDDO

!  Saisie de la locomotive

        IOTP = NSATEM
        ZLAT = Z_DONNEES(16,JO)
        ZLON = Z_DONNEES(17,JO)
        WRITE (CLLAT(2:11),'(F10.5)') ZLAT
        WRITE (CLLON(2:11),'(F10.5)') ZLON
        IOCH     = 0
        INUACOUV = 0
        IMETINV  = 0

! lecture sur 6 bits - ok car 3 non utilisés
!  inuacouv  32     incv  1  clair
!            16           2  partiellement couvert
!             8           3  nuageux
!             0           0  non defini
! decodage des 2 ensembles
!  imetinv    2   imtinv  0  non defini
!             1           1
        IF ( Z_DONNEES(26,JO).NE.RABSI ) THEN
          IMETHOD  = NINT( Z_DONNEES(26,JO) )
	  IMETINV  = IBITS(IMETHOD,6,2)
!          INUACOUV = IBITS(IMETHOD,0,6)
          SELECT CASE (IMETHOD) ! adaptation temporaire Pb nesdis
	  CASE (160)
	    INUACOUV = 32
	  CASE (128)
	    INUACOUV = 8
	  CASE (32)
	    INUACOUV = 32
	  CASE (16)
	    INUACOUV = 16
	  CASE (8)
	    INUACOUV = 8
          CASE DEFAULT
	    INUACOUV = 0
          END SELECT
          INCV     = ICODCN(INUACOUV)
          IMTINV   = ICODMI(IMETINV)
          IF ( INCV.EQ.0 ) THEN
            IPBCOUV = IPBCOUV + 1
            ILSAUTE=1
          ENDIF
        ENDIF

! controle du scan
        ISCAN = NINT(Z_DONNEES(18,JO))
        IF ( ISCAN.GT.56 .OR. ISCAN.LT.1 ) THEN
          IPBSC1  = IPBSC1 + 1
          ILSAUTE=1
        ENDIF
        ISCAN = MAX(2,ISCAN)
        ISCAN = MIN(55,ISCAN)
        KSCPOS = 1 + (ISCAN-2)/3
        IF ( KSCPOS.LT.1 .OR. KSCPOS.GT.18 ) THEN
          IPBSC2 = IPBSC2 + 1
          ILSAUTE = 1
        ENDIF
        IF ( ILSAUTE.EQ.1 ) CYCLE BOUCLE_MESSAGE

        IRETOVS = IRETOVS + 1

! appel pour format TOVS120	
        CDTYPM='ATOVS     '
        ITERMER = 3
        IF (Z_DONNEES(20,JO).NE.RABSI) ITERMER = NINT(Z_DONNEES(20,JO))
        CALL OULAN_CAROBS(IOTP,CDTYPM,INCV,IMTINV,ITERMER,ZLAT,IOCH)

        IDAT = NINT( Z_DONNEES( 7,JO) ) * 10000  +
     &         NINT( Z_DONNEES( 8,JO) ) * 100    +
     &         NINT( Z_DONNEES( 9,JO) )
        IETM = NINT( Z_DONNEES(10,JO) ) * 10000  +
     &         NINT( Z_DONNEES(11,JO) ) * 100    +
     &         FLOOR( Z_DONNEES(12,JO) )
        INOSAT = 3
        IF ( Z_DONNEES(1,JO).NE.RABSI ) THEN
          IINDIC = NINT( Z_DONNEES(1,JO) )
          WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
          ILPREND = 0
          DO JSAT=1,MNBSATSEL(N_ATOVS)
            IF ( IINDIC.EQ.MNOSATSEL(N_ATOVS,JSAT) ) ILPREND = 1
          ENDDO
          IF ( ILPREND.EQ.0 ) THEN
            ILYEST = 0
            DO JSAT=1,I_NB_SAT_OUT
              IF ( CLINDIC(8:10).EQ.CLSATOUT(JSAT) ) ILYEST = JSAT
            ENDDO
            IF ( ILYEST.EQ.0 ) THEN
              I_NB_SAT_OUT = I_NB_SAT_OUT + 1
              IF ( I_NB_SAT_OUT.LE.10 ) THEN
                CLSATOUT(I_NB_SAT_OUT)  = CLINDIC(8:10)
                INBSATOUT(I_NB_SAT_OUT) = 1
              ENDIF
            ELSE IF ( ILYEST.LE.10 ) THEN
              INBSATOUT(ILYEST) = INBSATOUT(ILYEST) + 1
            ENDIF
            CYCLE BOUCLE_MESSAGE
          ENDIF

! incrementation pour decompte

          ILENVE = 0
          DO JNST=1,INUMST
            IF ( IINDIC.EQ.ISTNUM(JNST) ) ILENVE = JNST
          ENDDO
          IF ( ILENVE.GT.0 ) THEN
            INOSAT = ILENVE
          ELSE
            INUMST = INUMST + 1
            ISTNUM(INUMST) = IINDIC
            INOSAT = INUMST
          ENDIF
        ELSE
          CYCLE
        ENDIF

        IF ( Z_DONNEES(5,JO).NE.RABSI )
     &    ISTD = INT(Z_DONNEES(5,JO)+REPSILON)

        ISTCLC(INOSAT,INCV)     = ISTCLC(INOSAT,INCV) + 1
        ISTLSQ(INOSAT,ITERMER)  = ISTLSQ(INOSAT,ITERMER)  + 1

!  information auxiliaire

! info numero 1 - NCMSOE, NCMCHU, NCMDPT, NCMSLC
        IVNM(1) = NVNUMB(59)
        IF ( Z_DONNEES(27,JO).NE.RABSI ) ZPOB(1) = Z_DONNEES(27,JO)
        ZPRL(1) = RABSO
        ZVAR(1) = FLOAT( INUACOUV )
        IFLG(1) = NINT(Z_DONNEES(18,JO))
! info numero 2 - NCMOZO, NCMPP1, NCMCLC, NCMLSQ
        IVNM(2) = NVNUMB(59)
        IF ( Z_DONNEES(30,JO).NE.RABSI ) ZPOB(2) = Z_DONNEES(30,JO)
        IF ( Z_DONNEES(38,JO).NE.RABSI ) ZPRL(2) = Z_DONNEES(38,JO)
        IF ( Z_DONNEES(31,JO).NE.RABSI ) ! (code 20011 -> 20010)
!     &	    ZVAR(2) = Z_DONNEES(31,JO)*8./100.
     &     ZVAR(2) = Z_DONNEES(31,JO)*100.
        IFLG(2) = ITERMER
! info numero 3 - (NCMHLS) NCMVS4(zang2), NCMSKT, NCMPP2
        IVNM(3) = NVNUMB(59)
        ZPOB(3) = Z_DONNEES(28,JO)
        ZPRL(3) = Z_DONNEES(35,JO)
        ZVAR(3) = Z_DONNEES(33,JO)

        INBP = 3

!  Saisie des wagons
!  -----------------

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    12     coordonnee verticale en Pascals

!  restitution des Tv moyens tovs 
! 1000/500 500/200  200/100  100/40
! a ces niveaux q=0  T=TV
	ZTVIR(:)=RABSO
	IP0=40 + 35*2  ! entete + Tb
! recherche et tests niveaux 20 et 50
        T20=Z_DONNEES(IP0+5,JO)
        T50=Z_DONNEES(IP0+8,JO)
	IF( (Z_DONNEES(IP0+4,JO).EQ.20.).AND.
     &    (Z_DONNEES(IP0+7,JO).EQ.50.) .AND.
     &    (T20.NE.RABSI).AND.(T50.NE.RABSI) ) THEN
          ZTVIR(5)=(T50*LOG(20./40.)+T20*LOG(40./50.))/LOG(20./50.)
        ENDIF
! recuperation des niveaux 100,200,500,1000
        DO J=1,4 
	  IF( (Z_DONNEES(IP0+ITNIV(J)*3-2,JO).EQ.ZPTVIR(5-J)).AND.
     &      (Z_DONNEES(IP0+ITNIV(J)*3-1,JO).NE.RABSI).AND.
     &      (Z_DONNEES(IP0+ITNIV(J)*3,JO).NE.RABSI) ) 
     &	    ZTVIR(5-J)=Z_DONNEES(IP0+ITNIV(J)*3-1,JO)
        ENDDO
! calcul des temperature moyennes et archivage
        DO J=1,4
	  IF( (ZTVIR(J).NE.RABSO).AND.(ZTVIR(J+1).NE.RABSO) ) THEN
            INBP = INBP + 1
            IVNM(INBP) = NVNUMB(67)
            ZPOB(INBP) = ZPTVIR(J+1)
            ZPRL(INBP) = ZPTVIR(J)
            ZVAR(INBP) = (ZTVIR(J)+ZTVIR(J+1))/2.
            IFLG(INBP) = 0
            IFLG(INBP) = KBITEC(IFLG(INBP),3,1)
            IFLG(INBP) = KBITEC(IFLG(INBP),3,3)
            IFLG(INBP) = KBITEC(IFLG(INBP),1,12)
          ENDIF
        ENDDO
	INBP0=INBP

!  profil de temperatures de brillances

	DO J1C = 1, IBLA

	  IP0=40
	  INBP=INBP0

	  IF ( ITARCH(1).EQ.J1C ) THEN                 ! HIRS
            DO JTB=1,19             
	      IP=IP0+(JTB-1)*2+1
              IF ( (Z_DONNEES(IP,JO).EQ.JTB).AND.
     &	        (Z_DONNEES(IP+1,JO).NE.RABSI)) THEN
                INBP = INBP + 1
                IVNM(INBP) = NVNUMB(50)
                ZPOB(INBP) = FLOAT(JTB)
                ZPRL(INBP) = RABSO
                ZVAR(INBP) = Z_DONNEES(IP+1,JO)
                IFLG(INBP) = 0
                IFLG(INBP) = KBITEC(IFLG(INBP),3,1)
                IFLG(INBP) = KBITEC(IFLG(INBP),3,3)
                IFLG(INBP) = KBITEC(IFLG(INBP),1,12)
              ENDIF
            ENDDO
	  ENDIF

	  IF ( ITARCH(2).EQ.J1C ) THEN               ! AMSUA
            DO JTB=21,35                
	      IP=IP0+(JTB-1)*2+1
              IF ( (Z_DONNEES(IP,JO).EQ.JTB).AND.
     &	        (Z_DONNEES(IP+1,JO).NE.RABSI)) THEN
                INBP = INBP + 1
                IVNM(INBP) = NVNUMB(50)
                ZPOB(INBP) = FLOAT(JTB)+7
                ZPRL(INBP) = RABSO
                ZVAR(INBP) = Z_DONNEES(IP+1,JO)
                IFLG(INBP) = 0
                IFLG(INBP) = KBITEC(IFLG(INBP),3,1)
                IFLG(INBP) = KBITEC(IFLG(INBP),3,3)
                IFLG(INBP) = KBITEC(IFLG(INBP),1,12)
              ENDIF
            ENDDO
          ENDIF

          INLV = INBP
          IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

          IF ( INBP.GT.3 ) THEN
            IF ( CL_DONNEES(3,JO)(1:2).EQ.'KW' ) THEN
              I_NB_NESDIS_P  = I_NB_NESDIS_P + 1
            ELSE IF ( CL_DONNEES(3,JO)(1:2).EQ.'LF' ) THEN
              I_NB_LANNION_P = I_NB_LANNION_P + 1
            ELSE
              I_NB_AUTRE_P   = I_NB_AUTRE_P + 1
            ENDIF

           write(wagon,fmt=wagon_prov) INBP
	   fmt_final = trim(adjustl(entete))//trim(adjustl(wagon))//")"

          WRITE (NULOBI,fmt_final) IRLN,IOTP,IOCH,ZLAT,ZLON,CLINDIC,
     &                     IDAT,IETM,ZALT,INLV,IRFL,ISTD,
     &                     (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),
     &                     IFLG(J),J=1,INBP)
            KNBMECR = KNBMECR + 1
            KNBWAG  = KNBWAG + INBP
            IF ( L_GEOPOINTS ) 
     &        WRITE (NULGEO,'(F11.5,F11.5,I5)') ZLON,ZLAT,IINDIC
          ENDIF
	ENDDO

      ENDDO BOUCLE_MESSAGE

!-----------------------------------------------------------------------

 300  WRITE (NULOUT,301) I_NB_MESS,IRETOVS,(IRETOVS*100.)/I_NB_MESS,
     &                   IPBLALO,IPBSC1,IPBSC2,IPBCOUV
C
      WRITE (NULOUT,302)
      DO JNST=1,INUMST
        ICLCTOT = ISTCLC(JNST,0) + ISTCLC(JNST,1) +
     &            ISTCLC(JNST,2) + ISTCLC(JNST,3)
        WRITE (NULOUT,303) ISTNUM(JNST),(ISTCLC(JNST,J),J=1,3),
     &                     ISTCLC(JNST,0),ICLCTOT
      ENDDO
      WRITE (NULOUT,304)
      DO JNST=1,INUMST
        ILSQTOT = ISTLSQ(JNST,0) + ISTLSQ(JNST,1) +
     &            ISTLSQ(JNST,2) + ISTLSQ(JNST,3)
        WRITE (NULOUT,303) ISTNUM(JNST),(ISTLSQ(JNST,J),J=0,3),ILSQTOT
      ENDDO
      WRITE (NULOUT,305) I_NB_NESDIS,I_NB_NESDIS_P,I_NB_LANNION,
     &                   I_NB_LANNION_P,I_NB_AUTRE,I_NB_AUTRE_P
      DO J=1,10
        IF ( INBSATOUT(J).GT.0 )
     &    WRITE (CLNBSATOUT(J),'(I6)') INBSATOUT(J)
      ENDDO
      IF ( I_NB_SAT_OUT.GT.0 ) WRITE (NULOUT,306) CLSATOUT,CLNBSATOUT

 301  FORMAT(/,' Nombre total de TOVS extraits   : ',I6,/,
     & ' Nombre de TOVS retenus',10X,': ',I6,'   ( ',F6.2,' % )',//,
     & ' probleme sur lat./lon.          : ',I6,/,
     & ' probleme sur compteur pos. no 1 : ',I6,/,
     & ' probleme sur compteur pos. no 2 : ',I6,/,
     & ' probleme sur couv. nuageuse     : ',I6,/)
 302  FORMAT(/,' couverture nuageuse    clair       partiel      nuag',
     &       'eux       pas d''info.      total',/,85('-'))
 303  FORMAT(' satellite ',I3,5X,4(I9,4X),I13)
 304  FORMAT(/,' masque terre/mer       terre',9X,'mer',10X,'cote',7X,
     &       'pas d''info.      total',/,85('-'))
 305  FORMAT(/,
     & '   producteur      nombre de messages extraits     nom',
     & 'bre de messsages retenus',//,5X,'NESDIS',20X,I5,27X,I5,/,5X,
     & 'Lannion',19X,I5,27X,I5,/,5X,'autre',21X,I5,27X,I5,/)
 306  FORMAT(/,' Satellites extraits, non retenus : ',10(3X,A3,2X),/,
     &       36X,10(A6,2X))

!-----------------------------------------------------------------------

      RETURN
      END
