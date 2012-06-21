SUBROUTINE PMPPST

!      *PMPPST*  - Post process of initials variances. (Local Predictability Model)

!     Purpose.
!     --------
!           Post process of initials variances.

!     Interface.
!     ----------
!        *CALL* *PMPPST*

!        Explicit arguments :     
!        --------------------     
!         None.        

!        Implicit arguments :
!        --------------------
!        YOMPM3A
!        YOMPM3B

!     Method.
!     -------
!        See documentation

!     Externals.         
!     ----------            


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup   *Meteo-France*

!     Modifications.
!     --------------
!        Original : 94-11-07
!        Modified : 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV    ,NSPEC2
USE YOMCST   , ONLY : ROMEGA
USE YOMLUN   , ONLY : NULUSR1
USE YOMGC    , ONLY : RCORI    ,OROG
USE YOMSP    , ONLY : SPA2
USE YOMPM3A  , ONLY : MPARAM   ,NPMOUT
USE YOMPM3B  , ONLY : RPOUR    ,RPOZ
USE YOMDYN   , ONLY : NLOSP
USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ





IMPLICIT NONE
REAL_B :: ZPHYS(NBDYSZ),ZSPEC(NSPEC2)
REAL_B :: ZSIGT(NDLON,NDGL,NFLEV),ZOUT(NDLON,NDGL),ZOUH(NDLON,NDGL)
REAL_B :: ZST(NSPEC2),ZSVOR(NSPEC2),ZSDIV(NSPEC2),ZTF(0:NFLEV)
REAL_B :: ZSHUM(NSPEC2),ZSIGH(NDLON,NDGL,NFLEV),ZHF(NFLEV)
REAL_B :: ZPSOL(NBDYSZ)
CHARACTER CLMCB*16,CLFA*12,CLFB*12
INTEGER_M :: IDATEF(11)

REAL_B :: ZPRESI(0:NFLEV),ZPRESG(NFLEV),ZSIGZ(NFLEV)
REAL_B :: ZCOEF(NFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: INBARI, IPRES, IREP, IROF, JBOU, JGL, JJPRES, JLEV, JLON, JSE

!     LOCAL REAL SCALARS
REAL_B :: ZCORI, ZPRES, ZSOL, ZTPP, ZOROG



!          Reading standard deviation file



CLMCB='UN_CADRE'
INBARI=0
CALL FAITOU(IREP,NULUSR1,.TRUE.,'ANALSTA42','OLD',.TRUE.,&
       &.TRUE.,2,1,INBARI,CLMCB)
CALL FADIES(IREP,NULUSR1,IDATEF)

DO JBOU=1,2
  IF (JBOU == 1) THEN
    MPARAM=130
  ELSE
    MPARAM=129
  ENDIF

  IF (MPARAM == 130) THEN
    CLFA='ETA.T       '
    CLFB=CLFA
  ELSEIF (MPARAM == 129) THEN
    CLFA='ETA.VOR     '
    CLFB='ETA.Z       '
  ELSE
    WRITE(NPMOUT,*) 'MPARAM Improper : ',MPARAM
    STOP
  ENDIF

  DO JLEV=1,NFLEV

    CALL FACILE(IREP,NULUSR1,'S',JLEV,CLFA,ZOUT  ,.FALSE.)
    DO JLON=1,NDLON
      DO JGL=1,NDGL
        ZSIGT(JLON,JGL,JLEV)=ZOUT(JLON,JGL)
      ENDDO
    ENDDO


  ENDDO

!         Post processing

  CALL SUINIF(0)

  DO JSE=1,NSPEC2
    ZSPEC(JSE)=SPA2(JSE,1)
  ENDDO
  CALL SPEREESM(1,1,ZSPEC,ZPSOL)


  DO JJPRES=1,3
    DO JGL=1,NDGL
      DO JLON=1,NDLON
        IROF=JLON+NSTAGP(JGL)
        ZOROG=OROG(IROF)
        IF (JJPRES == 1) THEN
          ZPRES=50000._JPRB
        ELSEIF (JJPRES == 2) THEN
          ZPRES=70000._JPRB
        ELSEIF (JJPRES == 3) THEN
          ZPRES=85000._JPRB
        ENDIF

        IF (NLOSP == 0) THEN
          ZSOL=EXP(ZPSOL(IROF))
        ELSE
          ZSOL=ZPSOL(IROF)
        ENDIF


        IF (MPARAM == 129) THEN
          ZCORI = MAX(ROMEGA,ABS(RCORI(IROF)))
          DO JLEV=1,NFLEV
            ZCOEF(JLEV) = RPOUR(JLEV,JLON,JGL)&
             &*ZCORI*RPOZ(JLEV,JLON,JGL)/(_TWO_*SQRT(_TWO_))
          ENDDO
        ELSE
          DO JLEV=1,NFLEV
            ZCOEF(JLEV) = 1
          ENDDO
        ENDIF
        DO JLEV=1,NFLEV
          ZTF(JLEV)=ZSIGT(JLON,JGL,JLEV)*ZCOEF(JLEV)
        ENDDO
        CALL PMOP(ZPRES,ZOROG,ZSOL,ZTPP,ZTF)
        ZOUT(JLON,JGL)=ZTPP

      ENDDO
    ENDDO

    IPRES=INT(ZPRES)
    CALL FAIENC(IREP,NULUSR1,'P',IPRES,CLFB,ZOUT ,.FALSE.)


  ENDDO

ENDDO

CALL FAIRME(IREP,NULUSR1,'UNKNOWN')

!         The end

STOP
RETURN
END SUBROUTINE PMPPST
