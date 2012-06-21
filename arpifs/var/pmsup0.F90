SUBROUTINE PMSUP0

!       PMSUP0*  -

!     Purpose.
!     --------

!      Construction des blocs diagonaux (1) utiles de la matrice
!      de variance covariance, chaque bloc etant lui meme
!      diagonal on ne conserve que sa diagonale.

!     Interface.
!     ----------
!        *CALL* *PMSUP0*

!     Explicit arguments :
!     --------------------

!     Implicit arguments :
!     --------------------


!     Method.
!     -------


!     Externals.
!     ----------
!        REESPESM
!        CAIN
!        FAITOU
!        FADIES
!        FACILE
!        SPEREESM
!        FAIRME
!        PMRESPE
!        CAININ

!     Reference.
!     ----------
!        None

!     Author.
!     -------


!     Modifications.
!     --------------

!     L.Isaksen    95-06-06 : Reordering of spectral arrays
!     M.Hamrud     95-12-22 : Change of ZPHYS layout
!     E.Andersson  96-08-01 : Precalculated SQRT(SCALP)
!     ------------------------------------------------------------------




#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,&
            &NFLEV    ,NSMAX    ,NSPEC2
USE YOMLAP   , ONLY : NASM0
USE YOMCST   , ONLY : RPI      ,RA
USE YOMLUN   , ONLY : NULOUT   ,NULUSR1
USE YOMGC    , ONLY : GELAM    ,GELAT
USE YOMKAL   , ONLY : RADINIT
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT
USE YOMPM3A  , ONLY : NLON     ,NGL      ,NPOINT   ,MPARAM
USE YOMPM3B  , ONLY : RNORM    ,VARI
USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
USE YOMCAIN  , ONLY : CAIN     ,CAININ


IMPLICIT NONE




REAL_B :: ZPHYS(NBDYSZ),ZSPEC(NDLON,NSPEC2)
REAL_B :: ZSIG(NDLON,NDGSA:NDGEN,NFLEV,4),ZCOR(NDLON,NDGL,NDGL)
REAL_B :: ZP0(NVADIM),ZSDIV(NSPEC2)
REAL_B :: ZPDG(NBDYSZ,NDLON)
REAL_B :: ZPDSP(NBDYSZ,NSPEC2)
REAL_B :: ZSPSP(NSPEC2,NSPEC2)
REAL_B :: ZGPS(NDLON,NDGL),ZGT(NDLON,NDGL),ZGVOR(NDLON,NDGL)
REAL_B :: ZGDIV(NDLON,NDGL)
CHARACTER CLNMCB*16
INTEGER_M :: IDATEF(11),IQP
REAL_B :: ZZDIS(NDLON,NDGL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOC, IFLEV, INBARI, IREP, J, JGL, JGL1,&
             &JGL2, JLEV, JLON, JLON1, JLON2, JN, JSE, &
             &JTIEN, JVAR

!     LOCAL REAL SCALARS
REAL_B :: ZCOSA, ZDIST, ZDLA, ZDLO, ZLA1, ZLA2, ZLO1,&
          &ZLO2, ZNDIV, ZNPS, ZNT, ZNVOR, ZPOLE, ZSLA, &
          &ZZCOR


!         *****************************************************
!         Calcul du facteur de normalisation (comme dans SUCOV)
!         *****************************************************

IBLOC=(NDLON*NSPEC2)/512 + 1
RADINIT=400000._JPRB
DO JGL=1,NDGL
  ZDIST = RA*(RPI/_TWO_ - GELAT(1+NSTAGP(JGL)))
  ZZCOR = EXP(-(ZDIST*ZDIST)/(_TWO_*RADINIT*RADINIT))
  DO JLON=1,NDLON
    ZPHYS(JLON+NSTAGP(JGL))=ZZCOR
  ENDDO
ENDDO


CALL REESPESM(1,1,ZSDIV,ZPHYS)
ZPOLE=_ZERO_
DO JN=0,NSMAX
  ZPOLE=ZPOLE+ZSDIV(NASM0(0)+2*JN)*SQRT(REAL(2*JN+1,JPRB))
ENDDO
WRITE(NULOUT,*) 'Correction de l attenuation : ',ZPOLE

!         ***************************** 
!         Lecture du champ d ecart type
!         *****************************



CALL CAIN (SCALP)
DO J=1,NVADIM
  SCALPSQRT(J)=SQRT(MAX(SCALP(J),_ZERO_))
ENDDO

CLNMCB='UN_CADRE'
INBARI=0
CALL FAITOU(IREP,30,.TRUE.,'ANALSTA42','OLD',.TRUE.,.TRUE.,2,1,INBARI,CLNMCB)
CALL FADIES(IREP,30,IDATEF)

CALL FACILE(IREP,30,'SURF',1,'ETA.PS        ',ZGPS   ,.FALSE.)

DO JLON=1,NDLON
  DO JGL=1,NDGL
    ZPHYS(JLON+NSTAGP(JGL))     = ZGPS(JLON,JGL)
    ZSIG (JLON,JGL,1,4)         = ZGPS(JLON,JGL)
  ENDDO
ENDDO
CALL REESPESM (1,1,ZSDIV,ZPHYS)
ZNPS=ZSDIV(1)

ZNT=_ZERO_
ZNVOR=_ZERO_
ZNDIV=_ZERO_
DO JLEV=1,NFLEV

  CALL FACILE(IREP,30,'S',JLEV,'ETA.T       ',ZGT    ,.FALSE.)
  CALL FACILE(IREP,30,'S',JLEV,'ETA.VOR     ',ZGVOR  ,.FALSE.)
  CALL FACILE(IREP,30,'S',JLEV,'ETA.DIV     ',ZGDIV  ,.FALSE.)

  DO JTIEN=1,NPOINT
    IF (MPARAM == 129)VARI(JTIEN,JLEV)=ZGVOR(NLON(JTIEN),NGL(JTIEN))
    IF (MPARAM == 130)VARI(JTIEN,JLEV)=ZGT  (NLON(JTIEN),NGL(JTIEN))
  ENDDO
  DO JLON=1,NDLON
    DO JGL=1,NDGL
      ZPHYS(JLON+NSTAGP(JGL))        = ZGT(JLON,JGL)
      ZSIG (JLON,JGL,JLEV,1)         = ZGT(JLON,JGL)
    ENDDO
  ENDDO
  CALL REESPESM (1,1,ZSDIV,ZPHYS)
  ZNT=ZNT+ZSDIV(1)/REAL(NFLEV,JPRB)

  DO JLON=1,NDLON
    DO JGL=1,NDGL
      ZPHYS(JLON+NSTAGP(JGL))        = ZGVOR(JLON,JGL)
      ZSIG (JLON,JGL,JLEV,2)         = ZGVOR(JLON,JGL)
    ENDDO
  ENDDO
  CALL REESPESM (1,1,ZSDIV,ZPHYS)
  ZNVOR=ZNVOR+ZSDIV(1)/REAL(NFLEV,JPRB)

  DO JLON=1,NDLON
    DO JGL=1,NDGL
      ZPHYS(JLON+NSTAGP(JGL))        = ZGDIV(JLON,JGL)
      ZSIG (JLON,JGL,JLEV,3)         = ZGDIV(JLON,JGL)
    ENDDO
  ENDDO
  CALL REESPESM (1,1,ZSDIV,ZPHYS)
  ZNDIV=ZNDIV+ZSDIV(1)/REAL(NFLEV,JPRB)


ENDDO
CALL FAIRME(IREP,30,'UNKNOWN')

CALL SUSPE0
IF (MPARAM == 130) THEN
  ZNPS  = ZNT/ZNPS
  ZNVOR = ZNT/ZNVOR
  ZNDIV = ZNT/ZNVOR
  ZNT   = _ONE_
ELSEIF (MPARAM == 129) THEN
  ZNPS  = ZNVOR/ZNPS
  ZNT   = ZNVOR/ZNT
  ZNDIV = _ONE_
  ZNVOR = _ONE_
ELSE
  WRITE(0,*) ' MPARAM Improper : ',MPARAM
  STOP
ENDIF

DO JSE=1,NSPEC2
  SPSP(JSE)=ZNPS
ENDDO
DO JLEV=1,NFLEV
  DO JSE=1,NSPEC2
    SPT(JLEV,JSE)=ZNT
    SPVOR(JLEV,JSE)=ZNVOR
    SPDIV(JLEV,JSE)=ZNDIV
  ENDDO
ENDDO
CALL CAININ (RNORM)

!         ************************************************************   
!         Construction de la matrice de correlation pour une longitude
!         ************************************************************

DO JLON=1,NDLON
  DO JGL1=1,NDGL
    DO JGL2=1,NDGL
      ZLO1 = GELAM(1    + NSTAGP(1)   )
      ZLA1 = GELAT(1    + NSTAGP(JGL1))
      ZLO2 = GELAM(JLON + NSTAGP(1)   )
      ZLA2 = GELAT(1    + NSTAGP(JGL2))
      ZSLA = ZLA1 + ZLA2
      ZDLA = ZLA1 - ZLA2
      ZDLO = ZLO1 - ZLO2
      ZCOSA = _HALF_*(COS(ZDLA)*(COS(ZDLO)+1) +COS(ZSLA)*(COS(ZDLO)-1))
      ZCOSA = MIN(MAX(-_ONE_,ZCOSA),_ONE_)
      ZDIST = RA*ACOS(ZCOSA)
      ZCOR(JLON,JGL1,JGL2)=EXP(-(ZDIST*ZDIST)/(_TWO_*RADINIT*&
       &RADINIT)) / ZPOLE
    ENDDO
  ENDDO
ENDDO

!         ***************************************       
!         Construction du bloc en point de grille
!         *************************************** 




DO JVAR=1,4
  IF (JVAR == 4) THEN
    IFLEV=1
  ELSE
    IFLEV=NFLEV
  ENDIF
  DO JLEV=1,IFLEV

    DO JGL1=1,NDGL
      DO JLON1=1,NDLON
        DO JGL2=1,NDGL
          DO JLON2=1,NDLON
            ZPDG(JLON2+NSTAGP(JGL2),JLON1)=ZCOR(IABS(JLON1-JLON2)+&
             &1 &
             &,JGL1,JGL2)*ZSIG(JLON1,JGL1,JLEV,JVAR)*ZSIG(JLON2,&
             &JGL2,JLEV,JVAR)
          ENDDO
        ENDDO
      ENDDO

!         *********************************   
!         Conversion dans l espace spectral
!         *********************************

      CALL REESPESM(NDLON,NDLON,ZSPEC,ZPDG)

!         ***************************   
!         Ecriture sur fichier tampon
!         ***************************

      WRITE(11) ZSPEC
    ENDDO

    REWIND(11)

    DO JGL=1,NDGL

!         *************************   
!         Lecture du fichier tampon
!         *************************

      READ(11) ZSPEC

!         *******************   
!         Transfer d''adresse
!         *******************

      DO JLON=1,NDLON
        DO JSE=1,NSPEC2
          ZPDSP(JLON+NSTAGP(JGL),JSE)=ZSPEC(JLON,JSE)
        ENDDO
      ENDDO
    ENDDO

!         *********************************   
!         Conversion dans l espace spectral
!         *********************************

    CALL REESPESM(NSPEC2,NSPEC2,ZSPSP,ZPDSP)

!         **************************   
!         Sauvegarde de la diagonale
!         **************************

    DO JSE=1,NSPEC2
      IF (JVAR == 1) THEN
        SPT(JLEV,JSE) = ZSPSP(JSE,JSE)
        SPQ(JLEV,JSE) = _ZERO_
      ELSEIF (JVAR == 2) THEN
        SPVOR(JLEV,JSE) = ZSPSP(JSE,JSE)
      ELSEIF (JVAR == 3) THEN
        SPDIV(JLEV,JSE) = ZSPSP(JSE,JSE)
      ELSEIF (JVAR == 4) THEN
        SPSP(JSE) = ZSPSP(JSE,JSE)
      ELSE
        WRITE(0,*) 'Pb in PMSUP0 , JVAR = ',JVAR
        STOP
      ENDIF
    ENDDO

    REWIND(11)

  ENDDO
ENDDO


!     DO JSE=1,NSPEC2 
!       SPSP(JSE)=0. 
!     ENDDO

CALL CAININ (ZP0)
REWIND(NULUSR1)
WRITE(NULUSR1) ZP0

!         *******     
!         The end
!         *******

RETURN
END SUBROUTINE PMSUP0
