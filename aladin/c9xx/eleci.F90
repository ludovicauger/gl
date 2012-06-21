SUBROUTINE ELECI (KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG     ,NDLON    ,NDGUNG    ,NDGUXG    ,NDLUNG    ,NDLUXG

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
!    R. El Khatib : 01-12-06 Cleaning sm variables


!     MODIFICATIONS
!     -------------
#endif
!---------------------------------------------------------------------
! INCLUDES
!---------------------------------------------------------------------
!---------------------------------------------------------------------
! ARGUMENTS
!---------------------------------------------------------------------

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNIVAU
INTEGER_M :: KNUM
INTEGER_M :: KREP
INTEGER_M :: KULOUT

REAL_B :: PS((NDLUXG-NDLUNG+1)*(NDGUXG-NDGUNG+1))
CHARACTER CDPREF*(*), CDSUFF*(*)
!---------------------------------------------------------------------
! LOCALS
!---------------------------------------------------------------------
REAL_B :: ZEXT(NDGLG*NDLON)
LOGICAL LLCOSP

!     LOCAL INTEGER SCALARS
INTEGER_M :: INC, INDEX1, INDEX2, INX, INY, ISHFT, JX, JY

!---------------------------------------------------------------------
LLCOSP=.FALSE.
CALL FACILE(KREP,KNUM,CDPREF,KNIVAU,CDSUFF,ZEXT,LLCOSP)
if (KREP /= 0) RETURN
!c
!c maybe check that the original field is in C+I+E:
!c should  call echien? to check KDOM=INIP(2)
!c
!c I am not convinced by the separation of ishft:
!c      anyway it is normally 0
ISHFT=NDLUNG-1
INC=NDLON
INY=NDGUXG-NDGUNG+1
INX=NDLUXG-NDLUNG+1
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
