      SUBROUTINE OULAN_NAMELIST
C-----------------------------------------------------------------------
C  SP OULAN_NAMELIST : lecture des NAMELISTS
C  -----------------
C  Auteur        : Ph. Caille                                   11/94
C  Modifications :
C-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)
C

#include "pardimo_oulan.h"
#include "nanbob_oulan.h"
#include "yomdirs_oulan.h"
#include "nadirs_oulan.h"
#include "yomnbob_oulan.h"
#include "yomdate_oulan.h"
#include "yomlwp_oulan.h"
#include "yomcsts_oulan.h"
C
      CHARACTER   CL_EXP_RESS_UTIL*31,CL_DATE_RESS_PROD*14
      CHARACTER   CL_DATE_RUTIL*14
      CHARACTER   CLTYPO(26)*3,CLMOIS(12)*9,CLADAT*20,CLERESO*10
      CHARACTER   CLIMP1*90,CLIMP2*90,CLIMP3*90,CLIMP4*90,CLIMP5*90
      CHARACTER   CLBLAN*30,CLNBOB(26)*5,CLABORT*15
      CHARACTER   CLINCR*3,CLRH2Q*3,CLFTSY*3
      INTEGER     ILNMOIS(12)
C
      CLADAT        = '                    '
      CLERESO       = '   heures '
      CLABORT       = 'EXT_NAME       '
      CDATDEB(1)    = '              '
      CDATDEB(2)    = '              '
      CDATFIN(1)    = '              '
      CDATFIN(2)    = '              '
C
      CLMOIS( 1)    = 'janvier  '
      CLMOIS( 2)    = 'fevrier  '
      CLMOIS( 3)    = 'mars     '
      CLMOIS( 4)    = 'avril    '
      CLMOIS( 5)    = 'mai      '
      CLMOIS( 6)    = 'juin     '
      CLMOIS( 7)    = 'juillet  '
      CLMOIS( 8)    = 'aout     '
      CLMOIS( 9)    = 'septembre'
      CLMOIS(10)    = 'octobre  '
      CLMOIS(11)    = 'novembre '
      CLMOIS(12)    = 'decembre '
C
      ILNMOIS( 1)   =  8
      ILNMOIS( 2)   =  8
      ILNMOIS( 3)   =  5
      ILNMOIS( 4)   =  6
      ILNMOIS( 5)   =  4
      ILNMOIS( 6)   =  5
      ILNMOIS( 7)   =  8
      ILNMOIS( 8)   =  5
      ILNMOIS( 9)   = 11
      ILNMOIS(10)   =  9
      ILNMOIS(11)   = 10
      ILNMOIS(12)   = 10
C
      CLIMP1( 1:45) = '  lat. nord zone A  : -xxx.xx   lat. nord zon'
      CLIMP1(46:90) = 'e B  : -xxx.xx   lat. nord zone C  : -xxx.xx '
      CLIMP2( 1:45) = '  lat. sud zone A   : -xxx.xx   lat. sud zone'
      CLIMP2(46:90) = ' B   : -xxx.xx   lat. sud zone C   : -xxx.xx '
      CLIMP3( 1:45) = '  lon. ouest zone A : -xxx.xx   lon. ouest zo'
      CLIMP3(46:90) = ' B   : -xxx.xx   lon. ouest zone C : -xxx.xx '
      CLIMP4( 1:45) = '  lon. est zone A   : -xxx.xx   lon. est zone'
      CLIMP4(46:90) = ' B   : -xxx.xx   lon. est zone C   : -xxx.xx '
      CLIMP5( 1:30) = '         LZONEA = .F.         '
      CLIMP5(31:60) = '         LZONEB = .F.         '
      CLIMP5(61:90) = '         LZONEC = .F.         '
C
      CLBLAN        = '                              '
C
C-----------------------------------------------------------------------
C
 100  CONTINUE
C
      OPEN (NULNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED')
      READ (NULNAM,NADIRS,ERR=101,END=102)
      REWIND (NULNAM)
      READ (NULNAM,NANBOB,ERR=103,END=104)
      CLOSE (NULNAM)
      GOTO 200
C
 101  WRITE (NULOUT,407)
      CALL OULAN_ERREUR(CLABORT)
C
 102  WRITE (NULOUT,408)
      CALL OULAN_ERREUR(CLABORT)
C
 103  WRITE (NULOUT,409)
      CALL OULAN_ERREUR(CLABORT)
C
 104  WRITE (NULOUT,410)
      CALL OULAN_ERREUR(CLABORT)
C
C-----------------------------------------------------------------------
C
 200  CONTINUE
C
C  Utilisation de la date passee en NAMELIST
C  -----------------------------------------
C
         IF ( NDATE.NE.0 ) THEN
            IANNEE = NDATE / 10000
            IMOIS  = MOD( NDATE/100 , 100 )
            IJOUR  = MOD( NDATE , 100 )
            IHEURE = NRESO
C
C  Calcul de la date d'utilisation des ressources
C  ----------------------------------------------
C
         ELSE
            CL_EXP_RESS_UTIL  = 'heure -00 0000                 '
            CL_DATE_RESS_PROD = CHAR(0)
            I_FORMAT          = 1
            CALL DMT_GET_DU_F( CL_EXP_RESS_UTIL , CL_DATE_RESS_PROD ,
     S                         I_FORMAT , CL_DATE_RUTIL , I_STATUS )
C
               IF ( I_STATUS.EQ.0 ) THEN
                  READ (CL_DATE_RUTIL( 1: 4),'(I4)') IANNEE
                  READ (CL_DATE_RUTIL( 5: 6),'(I2)') IMOIS
                  READ (CL_DATE_RUTIL( 7: 8),'(I2)') IJOUR
                  READ (CL_DATE_RUTIL( 9:10),'(I2)') IHEURE
                  NDATE = IANNEE*10000 + IMOIS*100 + IJOUR
                  NRESO = IHEURE
               ELSE
                  WRITE (NULOUT,*) ' Probleme DMT_GET_DU_F ',
     S                             '  status = ',I_STATUS
                  CALL OULAN_ERREUR(CLABORT)
               ENDIF
C
         ENDIF
C
C  Calcul des fourchettes temporelles
C  ----------------------------------
C
      IHHMNM1 = NDIFFM1
      IHHMNP1 = NDIFFP1
      IHHMNM2 = NDIFFM2
      IHHMNP2 = NDIFFP2
C
      CALL OULAN_FOUR(IANNEE,IMOIS,IJOUR,IHEURE,IHHMNM1,IHHMNP1,
     S                IHHMNM2,IHHMNP2,CDATDEB,CDATFIN)
C
C  Preparation des impressions
C  ---------------------------
C
         IF ( IJOUR.LE.9 ) THEN
            WRITE (CLADAT(1:1),'(I1)') IJOUR
            ID = 3
         ELSE
            WRITE (CLADAT(1:2),'(I2)') IJOUR
            ID = 4
         ENDIF
C
      CLADAT(ID:ID+8) = CLMOIS(IMOIS)
      ID = ID + ILNMOIS(IMOIS)
      WRITE (CLADAT(ID:ID+3),'(I4)') IANNEE
C
         IF ( NRESO.LE.9 ) THEN
            CLERESO(1:1) = '0'
            WRITE (CLERESO(2:2),'(I1)') NRESO
            IF ( NRESO.LE.1 ) CLERESO(9:9) = ' '
         ELSE
            WRITE (CLERESO(1:2),'(I2)') NRESO
         ENDIF
C
         DO 201 J=1,26
         CLTYPO(J) = '   '
         CLNBOB(J) = '     '
 201     CONTINUE
C
      IF ( LSYNOP      ) CLTYPO( 1) = '.T.'
      IF ( LSHIP       ) CLTYPO( 2) = '.T.'
      IF ( LSYNOR      ) CLTYPO( 3) = '.T.'
      IF ( LAIREP      ) CLTYPO( 4) = '.T.'
      IF ( LAMDAR      ) CLTYPO( 5) = '.T.'
      IF ( LACAR       ) CLTYPO( 6) = '.T.'
      IF ( LSATOB      ) CLTYPO( 7) = '.T.'
      IF ( LSATGEO     ) CLTYPO( 8) = '.T.'
      IF ( LBUOY       ) CLTYPO( 9) = '.T.'
      IF ( LBATHY      ) CLTYPO(10) = '.T.'
      IF ( LTESAC      ) CLTYPO(11) = '.T.'
      IF ( LTEMP       ) CLTYPO(12) = '.T.'
      IF ( LTEMPSHIP   ) CLTYPO(13) = '.T.'
      IF ( LTEMPDROP   ) CLTYPO(14) = '.T.'
      IF ( LTEMPMOBIL  ) CLTYPO(15) = '.T.'
      IF ( LPILOT      ) CLTYPO(16) = '.T.'
      IF ( LPILOTSHIP  ) CLTYPO(17) = '.T.'
      IF ( LPILOTMOBIL ) CLTYPO(18) = '.T.'
      IF ( LEUROPROFIL ) CLTYPO(19) = '.T.'
      IF ( LSATEM      ) CLTYPO(20) = '.T.'
      IF ( LTOVS120    ) CLTYPO(21) = '.T.'
      IF ( LERS1UWI    ) CLTYPO(22) = '.T.'
C
         IF ( LZONEA ) THEN
            WRITE (CLIMP1(23:26),'(I4)') INT(ALANZA)
            WRITE (CLIMP1(27:29),'(I3)') MOD(NINT(ALANZA*100.),100)+100
            CLIMP1(27:27) = '.'
            WRITE (CLIMP2(23:26),'(I4)') INT(ALASZA)
            WRITE (CLIMP2(27:29),'(I3)') MOD(NINT(ALASZA*100.),100)+100
            CLIMP2(27:27) = '.'
            WRITE (CLIMP3(23:26),'(I4)') INT(ALOOZA)
            WRITE (CLIMP3(27:29),'(I3)') MOD(NINT(ALOOZA*100.),100)+100
            CLIMP3(27:27) = '.'
            WRITE (CLIMP4(23:26),'(I4)') INT(ALOEZA)
            WRITE (CLIMP4(27:29),'(I3)') MOD(NINT(ALOEZA*100.),100)+100
            CLIMP4(27:27) = '.'
            CLIMP5(20:20) = 'T'
         ELSE
            CLIMP1( 1:30) = CLBLAN
            CLIMP2( 1:30) = CLBLAN
            CLIMP3( 1:30) = CLBLAN
            CLIMP4( 1:30) = CLBLAN
         ENDIF
C
         IF ( LZONEB ) THEN
            WRITE (CLIMP1(53:56),'(I4)') INT(ALANZB)
            WRITE (CLIMP1(57:59),'(I3)') MOD(NINT(ALANZB*100.),100)+100
            CLIMP1(57:57) = '.'
            WRITE (CLIMP2(53:56),'(I4)') INT(ALASZB)
            WRITE (CLIMP2(58:59),'(I3)') MOD(NINT(ALASZB*100.),100)+100
            CLIMP2(57:57) = '.'
            WRITE (CLIMP3(53:56),'(I4)') INT(ALOOZB)
            WRITE (CLIMP3(58:59),'(I3)') MOD(NINT(ALOOZB*100.),100)+100
            CLIMP3(57:57) = '.'
            WRITE (CLIMP4(53:56),'(I4)') INT(ALOEZB)
            WRITE (CLIMP4(58:59),'(I3)') MOD(NINT(ALOEZB*100.),100)+100
            CLIMP4(57:57) = '.'
            CLIMP5(50:50) = 'T'
         ELSE
            CLIMP1(31:60) = CLBLAN
            CLIMP2(31:60) = CLBLAN
            CLIMP3(31:60) = CLBLAN
            CLIMP4(31:60) = CLBLAN
         ENDIF
C
         IF ( LZONEC ) THEN
            WRITE (CLIMP1(83:86),'(I4)') INT(ALANZC)
            WRITE (CLIMP1(87:89),'(I3)') MOD(NINT(ALANZC*100.),100)+100
            CLIMP1(87:87) = '.'
            WRITE (CLIMP2(83:86),'(I4)') INT(ALASZC)
            WRITE (CLIMP2(87:89),'(I3)') MOD(NINT(ALASZC*100.),100)+100
            CLIMP2(87:87) = '.'
            WRITE (CLIMP3(83:86),'(I4)') INT(ALOOZC)
            WRITE (CLIMP3(87:89),'(I3)') MOD(NINT(ALOOZC*100.),100)+100
            CLIMP3(87:87) = '.'
            WRITE (CLIMP4(83:86),'(I4)') INT(ALOEZC)
            WRITE (CLIMP4(87:89),'(I3)') MOD(NINT(ALOEZC*100.),100)+100
            CLIMP4(87:87) = '.'
            CLIMP5(80:80) = 'T'
         ELSE
            CLIMP1(61:90) = CLBLAN
            CLIMP2(61:90) = CLBLAN
            CLIMP3(61:90) = CLBLAN
            CLIMP4(61:90) = CLBLAN
         ENDIF
C
         IF ( LINCRE ) THEN
            NRESUPD  = 1
            NODEPT   = 0
            CLINCR   = '.T.'
C
            NLNRBI   = 1
            NLNRBC   = 0
            NLNRBR   = NRESUPD*(4+NODEPT) + 2
            NCMRBL   = NLNRBI + NLNRBR + NLNRBC
            NCMLBO   = NCMFBL + NCMRBL + NCMOBL
            NCMRBPIO = NRESUPD*(4+NODEPT) + NCMRBPIO
            NCMRBOE  = NRESUPD*(4+NODEPT) + NCMRBOE
         ELSE
            NRESUPD = 0
            NODEPT  = 0
            CLINCR  = '.F.'
         ENDIF
C
         IF ( LRH2Q ) THEN
            CLRH2Q  = '.T.'
         ELSE
            CLRH2Q  = '.F.'
         ENDIF
C
         IF ( LFTSYSUP ) THEN
            CLFTSY  = '.T.'
         ELSE
            CLFTSY  = '.F.'
         ENDIF
C
      IF ( LSYNOP      ) WRITE (CLNBOB( 1),'(I5)') NBSYNOP
      IF ( LSHIP       ) WRITE (CLNBOB( 2),'(I5)') NBSHIP
      IF ( LSYNOR      ) WRITE (CLNBOB( 3),'(I5)') NBSYNOR
      IF ( LAIREP      ) WRITE (CLNBOB( 4),'(I5)') NBAIREP
      IF ( LAMDAR      ) WRITE (CLNBOB( 5),'(I5)') NBAMDAR
      IF ( LACAR       ) WRITE (CLNBOB( 6),'(I5)') NBACAR
      IF ( LSATOB      ) WRITE (CLNBOB( 7),'(I5)') NBSATOB
      IF ( LSATGEO     ) WRITE (CLNBOB( 8),'(I5)') NBSATGEO
      IF ( LBUOY       ) WRITE (CLNBOB( 9),'(I5)') NBBUOY
      IF ( LBATHY      ) WRITE (CLNBOB(10),'(I5)') NBBATHY
      IF ( LTESAC      ) WRITE (CLNBOB(11),'(I5)') NBTESAC
      IF ( LTEMP       ) WRITE (CLNBOB(12),'(I5)') NBTEMP
      IF ( LTEMPSHIP   ) WRITE (CLNBOB(13),'(I5)') NBTEMPSHIP
      IF ( LTEMPDROP   ) WRITE (CLNBOB(14),'(I5)') NBTEMPDROP
      IF ( LTEMPMOBIL  ) WRITE (CLNBOB(15),'(I5)') NBTEMPMOBIL
      IF ( LPILOT      ) WRITE (CLNBOB(16),'(I5)') NBPILOT
      IF ( LPILOTSHIP  ) WRITE (CLNBOB(17),'(I5)') NBPILOTSHIP
      IF ( LPILOTMOBIL ) WRITE (CLNBOB(18),'(I5)') NBPILOTMOBIL
      IF ( LEUROPROFIL ) WRITE (CLNBOB(19),'(I5)') NBEUROPROFIL
      IF ( LSATEM      ) WRITE (CLNBOB(20),'(I5)') NBSATEM
      IF ( LTOVS120    ) WRITE (CLNBOB(21),'(I5)') NBTOVS120
      IF ( LERS1UWI    ) WRITE (CLNBOB(22),'(I5)') NBERS1UWI
C
C-----------------------------------------------------------------------
C
C  Impressions
C  -----------
C
 300  CONTINUE
C
      IF ( LFTSYSUP ) THEN
        WRITE (NULOUT,401) CLADAT,CLERESO,CDATDEB(1),CDATFIN(1),
     &                     CDATDEB(2),CDATFIN(2),CDATDEB(3),CDATFIN(3)
      ELSE
        WRITE (NULOUT,406) CLADAT,CLERESO,CDATDEB(1),CDATFIN(1),
     &                     CDATDEB(2),CDATFIN(2)
      ENDIF
      WRITE (NULOUT,402)
      WRITE (NULOUT,403) (CLTYPO(J),J=1,22)
      WRITE (NULOUT,404) CLIMP5,CLIMP1,CLIMP2,CLIMP3,CLIMP4
      WRITE (NULOUT,405)
      WRITE (NULOUT,403) (CLNBOB(J),J=1,22)
      WRITE (NULOUT,411) CLRH2Q,CLINCR,NRESUPD,NODEPT,CLFTSY,NINIT
C
C-----------------------------------------------------------------------
C
C  Formats
C  -------
C
 400  CONTINUE
C
 401  FORMAT(//,'     C O N S T I T U T I O N    D E S    F I C H I E ',
     &       'R S    D '' O B S E R V A T I O N S ',//,25X,' P O U R  ',
     &       '  A R P E G E   -   O U L A N ',///,'  Date demandee',13X,
     &       ': ',A20,/,'  Reseau demande',12X,': ',A10,/,'  Fourchett',
     &       'es d''extraction  : ',A14,' - ',A14,/,30X,A14,' - ',A14,/,
     &       30X,A14,' - ',A14,/)
 402  FORMAT(/,'     Messages a extraires ')
 403  FORMAT(/'  SYNOP      : ',A5,'    SHIP        : ',A5,'    SYNOR ',
     &  '     : ',A5,/,'  AIREP      : ',A5,'    AMDAR       : ',A5,
     &  '    ACAR       : ',A5,/,'  SATOB      : ',A5,'    SATGEO     ',
     &  ' : ',A5,/,'  BUOY       : ',A5,'    BATHY       : ',A5,'    T',
     &  'ESAC      : ',A5,/,'  TEMP       : ',A5,'    TEMPSHIP    : ',
     &  A5,'    TEMPDROP   : ',A5,'    TEMPMOBIL  : ',A5,/,'  PILOT   ',
     &  '   : ',A5,'    PILOTSHIP   : ',A5,'    PILOTMOBIL : ',A5,'   ',
     &  ' EUROPROFIL : ',A5,/,'  SATEM      : ',A5,'    TOVS120     : ',
     &  A5,/,'  ERS1UWI    : ',A5,/)
 404  FORMAT('     Zones geographiques de recherche ',//,
     &       A90,//,A90,/,A90,/,A90,/,A90,/)
 405  FORMAT(/,'     Nombres maximum de messages a extraire ')
 406  FORMAT(//,'     C O N S T I T U T I O N    D E S    F I C H I E ',
     &       'R S    D '' O B S E R V A T I O N S ',//,25X,' P O U R  ',
     &       '  A R P E G E   -   O U L A N ',///,'  Date demandee',13X,
     &       ': ',A20,/,'  Reseau demande',12X,': ',A10,/,'  Fourchett',
     &       'es d''extraction  : ',A14,' - ',A14,/,30X,A14,' - ',A14,/)
 407  FORMAT(/,' Erreur de lecture sur la NAMELIST NADIRS ',/)
 408  FORMAT(/,' Fin du fichier des NAMELIST sans la NAMELIST NADIRS',/)
 409  FORMAT(/,' Erreur de lecture sur la NAMELIST NANBOB ',/)
 410  FORMAT(/,' Fin du fichier des NAMELIST sans la NAMELIST NANBOB',/)
 411  FORMAT(/,' LRH2Q     = ',A3,/,' LINCRE    = ',A3,'     NRESUPD = '
     &       ,I1,/,21X,'NODEPT  = ',I1,/,' LFTSYSUP  = ',A3,//,' NINIT '
     &       ,'    = ',I2,/)
C
C-----------------------------------------------------------------------
C
      RETURN
      END
