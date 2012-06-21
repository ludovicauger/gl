      SUBROUTINE ELECI (KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)


      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX

#ifdef DOC
!**** *ELECI*

!     PURPOSE
!     -------
!     Read grid-point field (C+I+E) with FACILE
!     Extract the C+I zone into PS

!**   INTERFACE
!     ---------

!     CALL ELECI (KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)
!    Arguments : KREP   (Sortie) ==> Code-reponse de FACILE
!                KNUM   (Entree) ==> Numero de l'unite logique;
!                CDPREF (Entree) ==> Prefixe eventuel du nom d'article;
!                KNIVAU (Entree) ==> Niveau vertical eventuel;
!                CDSUFF (Entree) ==> Suffixe eventuel du nom d'article;
!    ( Tableau ) PS     (Sortie) ==> Valeurs REELLES du champ sur C+I
!c
!c !!! not yet used: KULOUT
!c
!                KULOUT (Entree) ==> Std output file unit

!     METHOD
!     ------


!     EXTERNALS
!     ---------
!     FACILE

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
      REAL PS((NDLUX-NDLUN+1)*(NDGUX-NDGUN+1))
      CHARACTER CDPREF*(*), CDSUFF*(*)
!---------------------------------------------------------------------
! LOCALS
!---------------------------------------------------------------------
      REAL ZEXT(NDGL*NDLON)
      LOGICAL LLCOSP
!---------------------------------------------------------------------
      LLCOSP=.FALSE.
      CALL FACILE(KREP,KNUM,CDPREF,KNIVAU,CDSUFF,ZEXT,LLCOSP)
      if (KREP.NE.0) RETURN
!c
!c maybe check that the original field is in C+I+E:
!c should  call echien? to check KDOM=INIP(2)
!c
!c I am not convinced by the separation of ishft: 
!c      anyway it is normally 0
      ISHFT=NDLUN-1
      INC=NDLON
      INY=NDGUX-NDGUN+1
      INX=NDLUX-NDLUN+1
! extract C+I zone:
      INDEX1=0
      INDEX2=0
      DO JY= 1, INY
        DO JX= 1, INX
          PS(JX+INDEX1)=ZEXT(JX+ISHFT+INDEX2)
        ENDDO
        INDEX1= INDEX1+INX
        INDEX2= INDEX2+INC
      ENDDO
      RETURN
      END SUBROUTINE ELECI
