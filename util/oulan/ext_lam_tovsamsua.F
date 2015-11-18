      SUBROUTINE EXT_LAM_TOVSAMSUA(KNBMESS,KNBMECR,CDTYPM,KNBWAG,       &
     &                         PLATN,PLATS,PLONO,PLONE,KPLEIN)
!-----------------------------------------------------------------------

      IMPLICIT LOGICAL(L)

#include "oulan_pardimo.h"
#include "oulan_yomtomv.h"
#include "oulan_yompin.h"
#include "oulan_yomdirs.h"
#include "oulan_yomnbob.h"
#include "oulan_yomdate.h"
#include "oulan_yomcsts.h"

      PARAMETER ( JP_NBX_PAR = 20      , JP_DIM_STRUCT = 30*132       )

      CHARACTER  CLLAT            * 12 , CLLON                     * 12
      CHARACTER  CDTYPM           * 10 , CL_NULL                   *  5

      CHARACTER  CL_TYPE_MESS     * 20 , CL_VERS_MESS              * 20
      CHARACTER  CL_MIN_DATE      * 14 , CL_MAX_DATE               * 14
      CHARACTER  CL_LAST_ARRIVED  *  1 , CL_LISTE_PARAM(1)         * 15
      CHARACTER  CL_LISTE_STAT(1) *  4 , CL_DONNEES(30*5,KNBMESS)  * 80
      CHARACTER  CL_AUTORISATION  * 30
      INTEGER    I_PAS_DE_TPS , I_NB_PARAM , I_TYPE_SORTIE , I_NBRE_STAT
      INTEGER    I_CQ_BDM(JP_DIM_STRUCT,KNBMESS)
      INTEGER    I_CODE_RETOUR_EXT , I_NB_MESS
      REAL       Z_DONNEES(JP_DIM_STRUCT,KNBMESS)

      DOUBLE PRECISION  DL_MIN_LAT , DL_MAX_LAT
      DOUBLE PRECISION  DL_MIN_LON , DL_MAX_LON

      CHARACTER CLINDIC*12
      INTEGER   ICODM(KNBMESS),IVNM(JP_NBX_PAR),IFLG(JP_NBX_PAR)
      INTEGER   INCQ(0:3),ICODL(0:3),ICODC(0:18),INOSAT(30),INBSAT(30)
      REAL      ZPOB(JP_NBX_PAR),ZPRL(JP_NBX_PAR),ZVAR(JP_NBX_PAR)

!===================================================================
      PARAMETER ( MAXSCL = 2000 , iANFOVS = 30 )
      INTEGER       idate(6),SATID(MAXSCL)
      INTEGER   IVNMA(MAXSCL,iANFOVS,JP_NBX_PAR)
      REAL      ZPOBA(MAXSCL,iANFOVS,JP_NBX_PAR),                       &
     &          ZPRLA(MAXSCL,iANFOVS,JP_NBX_PAR),                       &
     &          ZVARA(MAXSCL,iANFOVS,JP_NBX_PAR)
      REAL      ZLATA(MAXSCL,iANFOVS),ZLONA(MAXSCL,iANFOVS)
      LOGICAL lamsua!(20)
      INTEGER   I_NB_MESS1(20),IT
      INTEGER   IS
      CHARACTER*7 amsua(20)
      data amsua /'amsua01','amsua02','amsua03','amsua04','amsua05',    &
     &          'amsua06','amsua07','amsua08','amsua09','amsua10',      &
     &          'amsua11','amsua12','amsua13','amsua14','amsua15',      &
     &          'amsua16','amsua17','amsua18','amsua19','amsua20'/

!===================================================================

#include "oulan_yombitu.h"

      CL_NULL  = 'NULL'//CHAR(0)

      INCQ(0) = 0
      INCQ(1) = 2
      INCQ(2) = 3
      INCQ(3) = 1

      ICODL(0) = 0
      ICODL(1) = 1
      ICODL(2) = 0
      ICODL(3) = 0

      ICODC( 0) = 1
      ICODC( 1) = 0
      ICODC( 2) = 0
      ICODC( 3) = 1
      ICODC( 4) = 0
      ICODC( 5) = 0
      ICODC( 6) = 0
      ICODC( 7) = 1
      ICODC( 8) = 0
      ICODC( 9) = 0
      ICODC(10) = 0
      ICODC(11) = 1
      ICODC(12) = 0
      ICODC(13) = 0
      ICODC(14) = 0
      ICODC(15) = 1
      ICODC(16) = 0
      ICODC(17) = 0
      ICODC(18) = 0

      IZERO     = 0
      ICQUN     = 1

      DO J=1,30
        INOSAT(J) = 0
        INBSAT(J) = 0
      ENDDO

      INUMST   = 0
      INBEXTOT = 0
      INBRETOT = 0

!-----------------------------------------------------------------------

!  Initialisations des arguments de la fonction d'extraction
!  ---------------------------------------------------------

!      CL_TYPE_MESS( 1:10) = CDTYPM
!      CL_TYPE_MESS(11:20) = '          '
!      CL_VERS_MESS        = '%                   '
!      CL_MIN_DATE         = CDATDEB(2)
!      CL_MAX_DATE         = CDATFIN(2)
!      CL_AUTORISATION     = 'OPER                          '
!      CL_LAST_ARRIVED     = 'Y'
!      CL_LISTE_STAT(1)    = 'NULL'
!      CL_LISTE_PARAM(1)   = 'NULL           '
!
      I_PAS_DE_TPS        = 0
      I_NB_PARAM          = 0
      I_TYPE_SORTIE       = 3
      I_NBRE_STAT         = 0
      I_NB_MESS           = KNBMESS
      I_NB_MESS_DEM       = KNBMECR

      DL_MIN_LAT          = PLATS
      DL_MAX_LAT          = PLATN
      DL_MIN_LON          = PLONO
      DL_MAX_LON          = PLONE


      KNBMECR = 0
      KPLEIN  = 0

!-----------------------------------------------------------------------

!  Extraction
!  ----------

      PRINT *,' '
      PRINT *,' Extraction des ',CDTYPM , 'MULTI!!!'
      PRINT *,' '

        lamsua=.FALSE.

        IS=0
        !if( 1.eq.-1) then
        do IT=1,20
        INQUIRE(FILE=amsua(IT),EXIST=lamsua) !(IT))
        WRITE(NULOUT,*) ' lamsua(',IT,') =',lamsua!(IT)
        WRITE(*,*) ' lamsua(',IT,') =',lamsua!(IT)
        WRITE(NULOUT,*) ' amsua(',IT,') =',amsua(IT)
        I_NB_MESS1(IT) = 0
        if (lamsua) then
           CALL  EXT_AMSUA_AAPP(SATID,IDATE,IS,I_NB_MESS1(IT),IVNMA,ZPOBA,ZPRLA,&
     &           ZVARA,ZLATA,ZLONA,amsua(IT),I_CODE_RETOUR_EXT)
           IS = IS+I_NB_MESS1(IT)
           PRINT *,'I_NB_MESS1(',IT,') = ', I_NB_MESS1(IT),IS
        endif
       end do
      I_NB_MESS = IS
      PRINT *,' '
      PRINT *,' Fin de l extraction '
      PRINT *,' '
      PRINT *,' I_NB_MESS =  ',i_nb_mess

         IF ( I_CODE_RETOUR_EXT.NE.0 .AND.                              &
     &        I_CODE_RETOUR_EXT.NE.1       ) THEN
            PRINT 101,CDTYPM,I_CODE_RETOUR_EXT
 101        FORMAT(/,' Probleme lors de l''extraction des ',A10,        &
     &             ' I_CODE_RETOUR_EXT = ',I2,/)
            RETURN
         ENDIF

      IF ( NINIT.EQ.1 ) RETURN

!-----------------------------------------------------------------------

!  Traitements
!  -----------

! 30 messages par paquet, 126 valeurs pour 1 message

      DO JOP=1,I_NB_MESS
        IFIN = 30
        IYET = I_NB_MESS_DEM - (JOP-1)*30
        IF ( IYET.LT.30 ) IFIN = IYET

        DO JO=1,IFIN
          INBEXTOT  = INBEXTOT + 1
          JOD       = (JO-1)*132
          IRLN      = NABSO
          IOTP      = NABSO
          IOCH      = NABSO
          ZLAT      = RABSO
          ZLON      = RABSO
          IDAT      = NABSO
          IETM      = NABSO
          ZALT      = RABSO
          INLV      = NABSO
          IRFL      = 11111
          ISTD      = 0
          CLINDIC   = " '        '"
          CLLAT     = '           '
          CLLON     = '           '
          ICQLAT    = 1
          ICQLON    = 1
          ICQDAT    = 1
          ICQETM    = 1
          ICQALT    = 1

          DO JA=1,JP_NBX_PAR
            IVNM(JA) = NABSO
            ZPOB(JA) = RABSO
            ZPRL(JA) = RABSO
            ZVAR(JA) = RABSO
            IFLG(JA) = NABSO
          ENDDO

!  Saisie de la locomotive

          IOTP = NSATEM
          ZLAT = ZLATA(JOP,JO) !Z_DONNEES(JOD+27,JOP)
          ZLON = ZLONA(JOP,JO) !Z_DONNEES(JOD+28,JOP)
!          IF ( I_CQ_BDM(JOD+27,JOP).EQ.2 .OR.                           &
!     &         I_CQ_BDM(JOD+28,JOP).EQ.2 ) CYCLE BOUCLE_MESSAGE
          WRITE (CLLAT(2:11),'(F10.5)') ZLAT
          WRITE (CLLON(2:11),'(F10.5)') ZLON

          CALL OULAN_CAROBS(IOTP,CDTYPM,IZERO,IZERO,IZERO,IZERO,        &
     &                      IZERO,IZERO,IZERO,ZLAT,IOCH)

          IDAT = IDATE(1)* 10000  +                                     &!NINT( Z_DONNEES(JOD+21,JOP) ) * 10000  +
     &           IDATE(2)* 100    +                                     &!NINT( Z_DONNEES(JOD+22,JOP) ) * 100    +
     &           IDATE(3)             !NINT( Z_DONNEES(JOD+23,JOP) )
          IETM = IDATE(4)* 10000  +                                     &!NINT( Z_DONNEES(JOD+24,JOP) ) * 10000  +
     &           IDATE(5)* 100    +                                     &!NINT( Z_DONNEES(JOD+25,JOP) ) * 100    +
     &           IDATE(6)             !NINT( Z_DONNEES(JOD+26,JOP) )

          IF ( SATID(JOP) .NE. RABSI .AND. SATID(JOP) .NE. 208  ) THEN
                                      !Z_DONNEES(JOD+12,JOP).NE.RABSI ) THEN
            IINDIC = SATID(JOP)
            WRITE (CLINDIC(8:10),'(I3.3)') IINDIC
            ILENVE = 0
            DO JNST=1,INUMST
              IF ( IINDIC.EQ.INOSAT(JNST) ) ILENVE = JNST
            ENDDO
            IF ( ILENVE.EQ.0 ) THEN
              INUMST = INUMST + 1
              ILENVE = INUMST
              INOSAT(INUMST) = IINDIC
            ENDIF
          ELSE
           GOTO 100 !CYCLE BOUCLE_MESSAGE
          ENDIF

           IRFL = ICQALT*10000 + ICQETM*1000 + ICQDAT*100 + ICQLON*10 + &
     &           ICQLAT

           ISTD = 0.                !INT(Z_DONNEES(JOD+10,JOP)+REPSILON)


!  informations auxiliaires

! info 1  NCMSSIA, NCMSCLA, NCMFOVA
          RABSIM = (-1)*RABSI
          IVNM(1) = NVNUMB(59)
          IF ( ZPOBA(JOP,JO,1).NE.RABSIM )                              &! Z_DONNEES(JOD+13,JOP).NE.RABSI )
     &      ZPOB(1) = ZPOBA(JOP,JO,1)      ! Z_DONNEES(JOD+13,JOP)
          IF ( ZPRLA(JOP,JO,1).NE.RABSIM )                              &! Z_DONNEES(JOD+16,JOP).NE.RABSI )
     &      ZPRL(1) = ZPRLA(JOP,JO,1)      ! Z_DONNEES(JOD+16,JOP)
          IF ( ZVARA(JOP,JO,1).NE.RABSIM )                              &! Z_DONNEES(JOD+17,JOP).NE.RABSI )
     &      ZVAR(1) = ZVARA(JOP,JO,1)      ! Z_DONNEES(JOD+17,JOP)

! info 2  NCMSTHA, NCMSAZA, NCMSABA

          IVNM(2) = NVNUMB(59)
          IF ( ZPOBA(JOP,JO,2).NE.RABSIM )                              &!Z_DONNEES(JOD+29,JOP).NE.RABSI )
     &      ZPOB(2) = ZPOBA(JOP,JO,2)       !Z_DONNEES(JOD+29,JOP)
          IF ( ZPRLA(JOP,JO,2).NE.RABSIM )                              &!Z_DONNEES(JOD+30,JOP).NE.RABSI )
     &      ZPRL(2) = ZPRLA(JOP,JO,2)       !Z_DONNEES(JOD+30,JOP)
          IF ( ZVARA(JOP,JO,2).NE.RABSIM )                              &!Z_DONNEES(JOD+31,JOP).NE.RABSI )
     &      ZVAR(2) = ZVARA(JOP,JO,2)       !Z_DONNEES(JOD+31,JOP)

! info 3  NCMSOZA, NCMSOBA

          IVNM(3) = NVNUMB(59)
          IF ( ZPOBA(JOP,JO,3).NE.RABSIM )                              &!Z_DONNEES(JOD+32,JOP).NE.RABSI )
     &      ZPOB(3) = ZPOBA(JOP,JO,3)       !Z_DONNEES(JOD+32,JOP)
          IF ( ZPRLA(JOP,JO,3).NE.RABSIM )                              &!Z_DONNEES(JOD+33,JOP).NE.RABSI )
     &      ZPRL(3) = ZPRLA(JOP,JO,3)      !Z_DONNEES(JOD+33,JOP)

          INBP = 3
          INBP1 = 3

!  Saisie des wagons

!  composition du code qualite (IFLG) :

!     bits 1 et 2   code qualite coordonnee verticale
!     bits 3 et 4   code qualite parametre mesure
!     bit    16     coordonnee verticale : numero de canal

          ICQCV = 3
          ICQPA = 3
          DO JTB=1,15
            !IF ( .NOT.LTAMSUATB(JTB) ) GOTO 200 !CYCLE BOUCLE_TB
            ID = JOD+42 + (JTB-1)*6
            INBP = INBP + 1
            IF ( ZVARA(JOP,JO,INBP) .NE. 999999. ) THEN
              INBP1 = INBP1 + 1
              IVNM(INBP1) = NVNUMB(50)
!             ZPOB(INBP1) = ZPOBA(JOP,JO,INBP)    !Z_DONNEES(ID+1,JOP)
              ZPOB(INBP1) = FLOAT(JTB)
              ZPRL(INBP1) = RABSO
              ZVAR(INBP1) = ZVARA(JOP,JO,INBP)   !Z_DONNEES(ID+6,JOP)
              ICQPA      = 3
!              IF ( I_CQ_BDM(ID+6,JOP).NE.NABSI )                        &
!     &          ICQPA = I_CQ_BDM(ID+6,JOP)
              IFLG(INBP1) = 0
              IFLG(INBP1) = KBITEC(IFLG(INBP1),ICQCV,1)
              IFLG(INBP1) = KBITEC(IFLG(INBP1),ICQPA,3)
              IFLG(INBP1) = KBITEC(IFLG(INBP1),ICQUN,16)
!              IFLG(INBP) = 32783
            ENDIF
 200     ENDDO !BOUCLE_TB
          INLV = INBP1
          IRLN = NCILET + INLV*NCILBO

!  Copie de l'observation sur le fichier d'obs.

          IF ( INBP-1.GT.3 ) THEN
            INBRETOT       = INBRETOT + 1
            INBSAT(ILENVE) = INBSAT(ILENVE) + 1
            WRITE (NULOBI,*) IRLN,IOTP,IOCH,CLLAT,CLLON,CLINDIC,        &
     &                       IDAT,IETM,ZALT,INLV,IRFL,ISTD,             &
     &                       (IVNM(J),ZPOB(J),ZPRL(J),ZVAR(J),          &
     &                       IFLG(J),J=1,INBP1)
            KNBMECR = KNBMECR + 1
            KNBWAG  = KNBWAG + 1
          ENDIF

 100  ENDDO !BOUCLE_MESSAGE

      ENDDO

      IF ( KNBMECR.EQ.I_NB_MESS_DEM ) KPLEIN = KNBMECR

!-----------------------------------------------------------------------

      WRITE (NULOUT,301) INBEXTOT,INBRETOT
      DO JNST=1,INUMST
        WRITE (NULOUT,302) INOSAT(JNST),INBSAT(JNST)
      ENDDO
      WRITE (NULOUT,303)

 301  FORMAT(/,'     Extraction des donnees TOVSAMSUA',/,5X,32('-'),//, &
     &  ' Nombre messages extraits   : ',I8,/,' Nombre messages rete',  &
     &  'nus    : ',I8,/)
 302  FORMAT(' Satellite :  ',I3,6X,I6,' messages')
 303  FORMAT(/)

      !end if

      RETURN
      END
