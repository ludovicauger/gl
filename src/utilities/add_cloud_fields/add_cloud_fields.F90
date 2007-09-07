      PROGRAM ADD_CLOUD_FIELDS


!   Programme specifique pour ajouter les 4 varaibles nuageuses dans un fichier ARPEGE
!  quand elles ne sont pas presentes dans le fichier donne en argument

!  USAGE : add_cloud_fields fichier

      PARAMETER (JPACK=280000)
      INTEGER IDATEF(11) 
      INTEGER INLOPA(500),INOZPA(500),IARG,JLEV,INIVER
      INTEGER ITRONC,IPNJP,IPNIP,INIP(500),ICOMPT,ICHAMP
      REAL ZSINLA(500),ZAHYBR(100),ZBHYBR(100),ZTAB(2*JPACK)
      CHARACTER CDSUFF(500)*12,CLLEC*24

      LOGICAL LLGARD, LLEXIS

!  Lecture du nom du fichier en argument

      IARG = 1
      CALL GETARG(IARG,CLLEC)
      
      write(6,*) '  '
      WRITE(6,*) 'Nom du fichier en input : ',CLLEC
      write(6,*) '  '

      CALL FAITOU(IREP,7,.TRUE.,CLLEC,'OLD',.FALSE.,&
     &              .FALSE.,1,200,INBARI,'CADRE')

      CALL FACIES ('CADRE',ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZFACDI,    &
     &             ITRONC,IPNJP,IPNIP,INIP(1),INOZPA(1),ZSINLA(1),&
     &             INIVER,ZPREFR,ZAHYBR,ZBHYBR,LLGARD)

!     CALL LFILAF(IREP,7,.FALSE.)

      write(6,*) 'Nb de niveaux verticaux : ',iniver
      write(6,*) '  '

      ZTAB(:) = 0.
      CDSUFF(1) = 'LIQUID_WATER'
      CDSUFF(2) = 'SOLID_WATER '
      CDSUFF(3) = 'RAIN        '
      CDSUFF(4) = 'SNOW        '

      ichamp=0
      DO JPAR=1,4
      ICOMPT=0
      DO JLEV=1,INIVER
        CALL   FANION(IREP,7,'S',JLEV,CDSUFF(JPAR),LLEXIS,.FALSE.,&
     &                INGRB,INBITS,ISTRON,IPUILA)
        IF(.NOT.LLEXIS)THEN
          CALL FAIENC(IREP,7,'S',JLEV,CDSUFF(JPAR),ZTAB,.FALSE.)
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

!     CALL LFILAF(IREP,7,.FALSE.)

      CALL FAIRME(IREP,7,'UNKNOWN')

      STOP
      END
