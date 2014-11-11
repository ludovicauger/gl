      PROGRAM ADD_CLOUD_FIELDS


!  Programme specifique pour ajouter les 4 variables nuageuses dans un fichier ARPEGE
!  quand elles ne sont pas presentes dans le fichier donne en argument

!  USAGE : add_cloud_fields fichier

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

      INTEGER(KIND=JPIM),PARAMETER :: JPACK=1000000
      INTEGER(KIND=JPIM),PARAMETER :: JPDIM=5000
      INTEGER(KIND=JPIM),PARAMETER :: JPLEV=150
      INTEGER(KIND=JPIM) :: IDATEF(11) 
      INTEGER(KIND=JPIM) :: INLOPA(JPDIM),INOZPA(JPDIM),IARG,JLEV,INIVER
      INTEGER(KIND=JPIM) :: ITRONC,IPNJP,IPNIP,INIP(JPDIM),ICOMPT,ICHAMP
      INTEGER(KIND=JPIM) :: IFIC
      REAL(KIND=JPRB) :: ZSINLA(JPDIM),ZAHYBR(JPLEV),ZBHYBR(JPLEV),ZTAB(2*JPACK)
      CHARACTER CDSUFF(JPDIM)*12,CLLEC*24
      INTEGER(KIND=JPIM) :: INBARI,INBITS,INGRB,IPUILA,IREP,ISTRON,ITYPTR
      INTEGER(KIND=JPIM) :: JPAR
      REAL(KIND=JPRB) :: ZCLOPO,ZFACDI,ZPREFR,ZSLAPO,ZSLOPO

      LOGICAL LLGARD, LLEXIS, LLCOSP

!  Lecture du nom du fichier en argument

      IARG = 1
      CALL GETARG(IARG,CLLEC)
      
      write(6,*) '  '
      WRITE(6,*) 'Nom du fichier en input : ',CLLEC
      write(6,*) '  '

      IFIC=23
      CALL FAITOU(IREP,IFIC,.TRUE.,CLLEC,'OLD',.FALSE.,&
     &              .FALSE.,1,200,INBARI,'CADRE')

      CALL FACIES ('CADRE',ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZFACDI,    &
     &             ITRONC,IPNJP,IPNIP,INIP(1),INOZPA(1),ZSINLA(1),&
     &             INIVER,ZPREFR,ZAHYBR,ZBHYBR,LLGARD)

!     CALL LFILAF(IREP,IFIC,.FALSE.)

      write(6,*) 'Nb de niveaux verticaux : ',iniver
      write(6,*) '  '

      ZTAB(:) = 0._JPRB
      CDSUFF(1) = 'LIQUID_WATER'
      CDSUFF(2) = 'SOLID_WATER '
      CDSUFF(3) = 'RAIN        '
      CDSUFF(4) = 'SNOW        '
      CDSUFF(5) = 'TKE         '
      CDSUFF(6) = 'CLOUD_FRACTI'

      ichamp=0
      DO JPAR=1,6
      ICOMPT=0
      DO JLEV=1,INIVER
        CALL   FANION(IREP,IFIC,'S',JLEV,CDSUFF(JPAR),LLEXIS,LLCOSP,&
     &                INGRB,INBITS,ISTRON,IPUILA)
        IF(.NOT.LLEXIS)THEN
          CALL FAIENC(IREP,IFIC,'S',JLEV,CDSUFF(JPAR),ZTAB,.FALSE.)
          ICOMPT = ICOMPT + 1
        ENDIF
      ENDDO
      if (icompt > 0) then
         write(6,*) 'Ajout du champ : ',CDSUFF(JPAR),'  sur ',ICOMPT,' niveaux'
         ichamp = ichamp + 1
      endif            
      ENDDO
      write(6,*) '  '
      if (ichamp == 0) then
         write(6,*) 'Aucun champ ajoute'
         write(6,*) '  '
      endif   

!     CALL LFILAF(IREP,IFIC,.FALSE.)

      CALL FAIRME(IREP,IFIC,'UNKNOWN')

      STOP
      ENDPROGRAM ADD_CLOUD_FIELDS
