      SUBROUTINE CALINCWDM
!****--------------------------------------------------------------------------
!****   CALINCWDM : LECTURE DES INCREMENTS DE CONTENU EN EAU DU SOL
!****   ---------   
!****   Auteur :       D. GIARD 09/96
!****--------------------------------------------------------------------------

!  BUT : LECTURE DES INCREMENTS PRECEDENTS DE CONTENU EN EAU DU SOL
!  ---   

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMME APPELE :  CHIEN et routines d'utilisation des fichiers LFI
!  ---------------------

!  MODIFICATIONS :
!  -------------
!     E. Bazile    01/97  Lecture du biais moyen de temperature et d'humidite
!     JF. Estrade  12/97  CALINCW --> CALINCWSM et CALINCWDM
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NFLEVG   ,NSMAX    ,NDGENL
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LRPOLE   ,LELAM
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,
     &            VP00     ,NGPTOT   ,NGPTOTG
      USE YOMMP    , ONLY : NSTA     ,NONL     ,NBSETSP  ,MYSETB   ,
     &            MYPROC   ,NPTRFLOFF,NSTRIN
      USE YOMOP    , ONLY : CNMCA    ,NAGDIO
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU
      USE QACVEG   , ONLY : CINCW    ,RINCW    ,RBIAT    ,RBIAH    ,
     &            NLISSEW

      IMPLICIT LOGICAL (L)

      INTEGER IDATEF(11)
      LOGICAL LLPRESENT(9)
      CHARACTER CLNOMF*16,CLSUFF*4,CLNOM*12,CLMESS(3)*40
      REAL ZREALG(NDLON*(NDGLG+2)), ZFIELDBUF(NGPTOTG)

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

      IREP = 0
      IARP = 3
      ILEN = 0
      IPOS = 0
      IUNIT= 64 

      LLFILE=.FALSE.
      LLPOLE=.FALSE.

      CLNOMF='ICMSH'//CNMEXP(1:4)//'LISSE  '
      CLSUFF=CINCW(1)(1:4)
      CLMESS(1)=' CHAMP 1 MANQUANT - PAS DE LISSAGE'
      CLMESS(2)=' CHAMP 2 MANQUANT - PAS DE LISSAGE'
      CLMESS(3)=' CHAMP 3 MANQUANT - PAS DE LISSAGE'

!**----------------------------------------------------------------------------
!**   2.    Ouverture du fichier.
!**         --------------------

!*    2.1.  Ouverture du fichier 

      IF (MYPROC.LE.NSTRIN) THEN

        WRITE(NULOUT,*)
     &        ' LISSAGE DES INCREMENTS DE CONTENU EN EAU DU SOL'
        INQUIRE(FILE=CLNOMF,EXIST=LLFILE)
        IF ( .NOT. LLFILE ) THEN
          WRITE(NULOUT,*)
     &          ' FICHIER D INCREMENTS ABSENT - PAS DE LISSAGE'
          RETURN
        ENDIF
        WRITE(NULOUT,*) ' OUVERTURE DU FICHIER D INCREMENTS'
 
!   dans le cas Aladin on lit le fichier avec CNMCA='CADRE ISBA'
 
      IF (LELAM) THEN
        CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,1,
     &              IARP,IARI,'CADRE ISBA      ')
      ELSE
        CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,1,
     &              IARP,IARI,CNMCA)
      ENDIF

!*    2.2.  Test de la geometrie 

        IF ( .NOT.LELAM )  THEN
          CALL CHIEN(CNMCA,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGLG,NDLON,
     &               NLOENG,NMENG,ZGAUSS,NHTYP,NFLEVG,VP00,VALH,VBH,
     &               LRPOLE,NQUAD,-1,NDGSAG,NDGENG,1.E-7,LLPOLE,NULOUT)
        ELSE
          CALL CCHIEN('CADRE ISBA      ',IUNIT,-1)
          LLPOLE= .FALSE.
        ENDIF

        IF ( LLPOLE ) THEN
          WRITE(NULOUT,*) ' POINTS AUX POLES PRESENTS DANS LE FICHIER '
        ELSE
          WRITE(NULOUT,*) ' POINTS AUX POLES ABSENTS DANS LE FICHIER !'
        ENDIF

!*    2.3.  Test date

        CALL FADIES(IREP,IUNIT,IDATEF)
        IDATF = IDATEF(1)*10000 + IDATEF(2)*100 + IDATEF(3)
        IRESF = IDATEF(4)*100 + IDATEF(5)
        WRITE(NULOUT,*) '  DATE INCREMENTS : ',IDATF
        WRITE(NULOUT,*) '  DATE ANALYSE    : ',NDATGU
        WRITE(NULOUT,*) '  RESEAU INCREMENTS : ',IRESF
        WRITE(NULOUT,*) '  RESEAU ANALYSE    : ',NRESGU
        IF ( IDATF.NE.NDATGU .OR. IRESF.NE.NRESGU ) THEN
          WRITE(NULOUT,*) ' DATE DES INCREMENTS ERRONEE: PAS DE LISSAGE'
          RETURN  
        ENDIF 

      ENDIF

!**----------------------------------------------------------------------------
!**   3.    Lecture des increments.
!**         ----------------------

      WRITE(NULOUT,*) ' LECTURE DES INCREMENTS DE CONTENU EN EAU DU SOL'
      NLISSEW=0
      INUM=0
      IFLD=0
      IF (LLPOLE) WRITE(NULOUT,*) 'BE CAREFUL WITH OPTION LLPOLE '

      DO J = 1 , 3
        INUM=INUM+1
        IFLD=IFLD+1
        IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
          CALL LFINFO(IREP,IUNIT,CINCW(J),ILEN,IPOS)
          IF ( ILEN.GT.0 ) THEN
            NLISSEW= NLISSEW + 1
            CALL FACILE(IREP,IUNIT,CLSUFF,0,CINCW(J)(5:16),ZREALG,
     &                  .FALSE.)
            LLPRESENT(IFLD)=.TRUE.
            INDX=0
            IF ( LLPOLE ) INDX=NLOENG(1)
            DO JGL = 1 , NDGLG
              DO JLON = 1 , NLOENG(JGL)
                ZFIELDBUF(IROF) = ZREALG(INDX+JLON)
              ENDDO
              INDX=INDX + NLOENG(JGL)
            ENDDO
            CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
            IROF=1
            DO JGL = 1 , NDGENL
              DO JLON =  NSTA(NPTRFLOFF+JGL,MYSETB) ,
     &                   NSTA(NPTRFLOFF+JGL,MYSETB)
     &                    +NONL(NPTRFLOFF+JGL,MYSETB)-1
                RINCW(JLON,JGL,J)=ZFIELDBUF(IROF)
                IROF=IROF+1
              ENDDO
            ENDDO
          ELSE
            WRITE(NULOUT,*) CLMESS(J)
            LLPRESENT(IFLD)=.FALSE.
            INUM=INUM-1
            GOTO  888
          ENDIF
        ENDIF
      ENDDO

!**----------------------------------------------------------------------------
!**   4.    Lecture de l'increment moyen de temperature.
!**         -------------------------------------------

      WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE T2M'

      CLSUFF='SURF'
      CLNOM='INC.TEMPERAT'
      CLNOMF='SURFINC.TEMPERAT'
      INUM=INUM+1
      IFLD=IFLD+1
      IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
        CALL LFINFO(IREP,IUNIT,CLNOMF,ILEN,IPOS)
        IF ( ILEN.GT.0 ) THEN
          CALL FACILE(IREP,IUNIT,CLSUFF,0,CLNOM,ZREALG,.FALSE.)
          LLPRESENT(IFLD)=.TRUE.
          INDX=0
          IF ( LLPOLE ) INDX=NLOENG(1)
          DO JGL = 1 , NDGLG
            DO JLON = 1 , NLOENG(JGL)
              ZFIELDBUF(IROF) = ZREALG(INDX+JLON)
            ENDDO
            INDX=INDX + NLOENG(JGL)
          ENDDO
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
          IROF=1
          DO JGL = 1 , NDGENL
            DO JLON =  NSTA(NPTRFLOFF+JGL,MYSETB),
     &           NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
              RBIAT(JLON,JGL)=ZFIELDBUF(IROF)
              IROF=IROF+1
            ENDDO
          ENDDO
        ELSE
          WRITE(NULOUT,*) 'PAS INCREMENT DE TEMPERATURE'
          INUM=INUM-1
          LLPRESENT(IFLD)=.FALSE.
          GOTO  888
        ENDIF
      ENDIF

!**----------------------------------------------------------------------------
!**   5.    Lecture de l'increment moyen d'humidite
!**         ---------------------------------------

      WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE Hu2M'

      CLSUFF='SURF'
      CLNOM='INC.HUMIDITE'
      CLNOMF='SURFINC.HUMIDITE'
      INUM=INUM+1
      IFLD=IFLD+1
      IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
        CALL LFINFO(IREP,IUNIT,CLNOMF,ILEN,IPOS)
        IF ( ILEN.GT.0 ) THEN
          CALL FACILE(IREP,IUNIT,CLSUFF,0,CLNOM,ZREALG,.FALSE.)
          LLPRESENT(IFLD)=.TRUE.
          INDX=0
          IF ( LLPOLE ) INDX=NLOENG(1)
          DO JGL = 1 , NDGLG
            DO JLON = 1 , NLOENG(JGL)
              ZFIELDBUF(IROF) = ZREALG(INDX+JLON)
            ENDDO
            INDX=INDX + NLOENG(JGL)
          ENDDO
          CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
          IROF=1
          DO JGL = 1 , NDGENL
            DO JLON =  NSTA(NPTRFLOFF+JGL,MYSETB) ,
     &           NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
              RBIAH(JLON,JGL)=ZFIELDBUF(IROF)
              IROF=IROF+1
            ENDDO
          ENDDO
        ELSE
          WRITE(NULOUT,*) 'PAS INCREMENT D HUMIDITE'
          INUM=INUM-1
          LLPRESENT(IFLD)=.FALSE.
          GOTO  888
        ENDIF
      ENDIF

!**----------------------------------------------------------------------------
      IF (MYPROC.LE.NSTRIN) CALL FAIRME(IREP,IUNIT,'UNKNOWN')

 888  IF (INUM.EQ.0) RETURN
      IFLDMAX=IFLD
      DO JFL = 1 , IFLDMAX
        IF (NAGDIO(1,INUM).NE.MYPROC) THEN
          IF (LLPRESENT(JFL)) THEN
            IF (JFL.EQ.1) CALL DISGRID(INUM,1,NGPTOT,RINCW(:,:,1))
            IF (JFL.EQ.2) CALL DISGRID(INUM,1,NGPTOT,RINCW(:,:,2))
            IF (JFL.EQ.3) CALL DISGRID(INUM,1,NGPTOT,RINCW(:,:,3))
            IF (JFL.EQ.4) CALL DISGRID(INUM,1,NGPTOT,RBIAT)
            IF (JFL.EQ.5) CALL DISGRID(INUM,1,NGPTOT,RBIAH)
          ENDIF
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE CALINCWDM
