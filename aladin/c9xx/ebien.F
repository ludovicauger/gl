      SUBROUTINE EBIEN (KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)


      USE YEMGEO   , ONLY : LBIPX    ,LBIPY
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NDGUN    ,NDGUX    ,NDLUN    ,NDLUX

#ifdef DOC
!**** *EBIEN*

!     PURPOSE
!     -------
!     Biperiodicize LAM (C+I) field PS and call FAIENC
!     Biperiodicisation d'un champs C+I 
!                       et stockage pt de grille (C+I+E)

!**   INTERFACE
!     ---------

!     CALL EBIEN (KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)
!    Arguments : KREP   (Sortie) ==> Code-reponse de FAIENC;
!                KNUM   (Entree) ==> Numero de l'unite logique;
!                CDPREF (Entree) ==> Prefixe eventuel du nom d'article;
!                KNIVAU (Entree) ==> Niveau vertical eventuel;
!                CDSUFF (Entree) ==> Suffixe eventuel du nom d'article;
!    ( Tableau ) PS     (Entree) ==> Valeurs REELLES du champ sur C+I
!                KULOUT (Entree) ==> Std output file unit

!     METHOD
!     ------


!     EXTERNALS
!     ---------
!     ETIBIHI
!     FAIENC

!     AUTHORS
!     -------
!     L. Gerard 4/06/1997


!     MODIFICATIONS
!     -------------
#endif
!---------------------------------------------------------------------
! INCLUDES
!---------------------------------------------------------------------
!---------------------------------------------------------------------
! ARGUMENTS
!---------------------------------------------------------------------
      REAL PS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1))
      CHARACTER CDPREF*(*), CDSUFF*(*)
!---------------------------------------------------------------------
! LOCALS
!---------------------------------------------------------------------
      REAL ZWR(NDLON*NDGL),ZWP(0:NDLSM,NDGSA:NDGEN)
      LOGICAL LLCOSP
!---------------------------------------------------------------------
!* Initializations

      LLCOSP=.FALSE.
      ZMAXI= -1E30
      ZMINI=  1E30

      DO J=1,NDGL*NDLON
        ZWR(J)= 0.
      ENDDO

      DO JJ=NDGSA,NDGEN
        DO J=0,NDLSM
          ZWP(J,JJ)= 0.
        ENDDO
      ENDDO

!* Transfert

      INDEX=0
      INY=NDGUX-NDGUN+1
      INX=NDLUX-NDLUN+1
      DO JY=1,INY
        DO JX=1,INX
          ZWP(JX+NDLUN-1,JY+NDGUN-1)=PS(INDEX+JX)
          IF(ZMAXI.LT.PS(INDEX+JX)) ZMAXI=PS(INDEX+JX)
          IF(ZMINI.GT.PS(INDEX+JX)) ZMINI=PS(INDEX+JX)
        ENDDO
        INDEX=INDEX+INX
      ENDDO

      WRITE(KULOUT,*) ' EBIEN: SAVING ',CDPREF,CDSUFF
      WRITE(KULOUT,*) ' => MAXIMUM VALUE: ',ZMAXI,
     &                ' MINIMUM VALUE: ',ZMINI

!* Biperiodicization.

      CALL ETIBIHI(NDLUN,NDLON,NDGUN,NDGL,1,NDLUX,NDGUX,0,NDLSM,
     &             NDGSA,NDGEN,ZWP,LBIPX,LBIPY,KULOUT)

      INDEX=0
      DO JY=1,NDGL
        DO JX=1,NDLON
          ZWR(INDEX+JX)=ZWP(JX,JY)
        ENDDO
        INDEX=INDEX+NDLON
      ENDDO

!* Writing

      CALL FAIENC(KREP,KNUM,CDPREF,KNIVAU,CDSUFF,ZWR,LLCOSP)

      RETURN
      END SUBROUTINE EBIEN
