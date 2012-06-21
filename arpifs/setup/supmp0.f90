      SUBROUTINE SUPMP0


      USE YOMLUN   , ONLY : NULOUT   ,NULUSR1
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NSEFRE   ,NSPEC2
      USE YOMCST   , ONLY : RPI      ,RDAY
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NSTTYP   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMCT0   , ONLY : CNMEXP   ,LIOGPP
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMLEG   , ONLY : RMU      ,RLATI
      USE YOMGC    , ONLY : GEMU
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMPM3A  , ONLY : NKVERT   ,MSMAX    ,MLON     ,MGL
      USE YOMPM3B  , ONLY : QVALH    ,QVBH
      USE YOMDPHY  , ONLY : NGP      ,NVOC     ,NVSO     ,NVEG     ,
     &            NVSC     ,NVSG     ,NVRS     ,NVXP2    ,NCOC     ,
     &            NCSS     ,NCSV     ,NCSN     ,NCWV     ,NCXP     ,
     &            NVWV     ,NVXP
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMPHYDS , ONLY : NFLDPTP
      USE QAPASS   , ONLY : JPNVS
      USE QACOSS   , ONLY : XPOHZ    ,XPOHUR   ,XPOHUD   ,XRNU
      USE QAGPSF   , ONLY : RCAPER

#ifdef DOC

!      *SUPMP0*  - Setup initial standard dev matrix.

!     Purpose.
!     --------
!           Transform standard deviation fields from operationel resolution
!           to Local Predictability Model resolution.

!     Interface.
!     ----------
!        *CALL* *SUPMP0*

!        Explicit arguments :  none
!        --------------------
!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                    FAITOU
!                    FADIES
!                    FACILE    (Logiciel de Fichier ARPEGE)
!                    FAIRME
!                    HORIBL    (Horizontal interpolation)
!                    USER_CLOCK timing

!     Reference.
!     ----------
!        none

!     Author.
!     -------
!        Yves Bouteloup  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 95-12-25
!        Modifications :  
!        Yves Bouteloup 96-07-14 : Now SUPMP0 is called by CALICE
!                         at the end of optimal interpolation job 
!        D.Dent         97-10-06 : Replace SECOND by USER_CLOCK
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - ZTAB does not contain any polar value and not polar values are
!            stored in elements 1 to NGPTOTG.
!          - cleaning: "NULOUT" and not "6" in "CALL SUGAW".
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      INTERFACE
#include "user_clock.h"
#include "extgpf.h"
      END INTERFACE

      CHARACTER CLWRIT*16,CLNOMG*16

!     Remark: the actual useful dimension of ZTAB is NGPTOTG.
!     Dimension is currently let to NDLON*(NDGL+2) for consistency with EXTGPF
      REAL ZTAB(NDLON*(NDGL+2))
      REAL ZIN(0:NDLON+2,-1:NDGL+2)
      REAL ZTSIN(0:NDLON+2,-1:NDGL+2),ZLSMIN(0:NDLON+2,-1:NDGL+2)
      REAL ZSIGD(NDLON,NDGSA:NDGEN),ZSIGV(NDLON,NDGSA:NDGEN)

      REAL ZPRESG(NKVERT),ZPRESI(0:NKVERT),ZVAH(0:NKVERT)
      REAL ZHUR(JPNVS),ZHUD(JPNVS),ZNU(JPNVS),ZHZ(JPNVS)
      REAL ZPOHUD(NKVERT,NDLON,NDGL),ZPOHUR(NKVERT,NDLON,NDGL)
      REAL ZPOZ  (NKVERT,NDLON,NDGL),ZRNU(NKVERT,NDLON,NDGL)

!  ==> output file !

      INTEGER IDATEF(11),INLOPA(MGL),INOZPA(MGL)
      REAL ZSINLA(MGL),ZW(MGL)
      DOUBLE PRECISION DLSINLA(MGL)
      REAL ZLAT(MLON,MGL),ZLONG(MLON,MGL)
      REAL ZAROUT(MLON,MGL),ZTSOUT(MLON,MGL),ZLSMOUT(MLON,MGL)

#include "fcttim.h"

!     ------------------------------------------------------------------
!*        1.   Definition of output frame
!              --------------------------

      CALL USER_CLOCK(PTOTAL_CP=ZTT1)
      WRITE(NULOUT,*) '  '
      WRITE(NULOUT,*) 'SUPMP0 : ----> Interpolation of initial stdv'
      WRITE(NULOUT,*) '  '

      CLWRIT='MYFRAME'
      CLNOMG='ICMSH'//CNMEXP(1:4)//'STA3   '

!    Output geometry

      IDGL2  = MGL
      IDGSA2 = 1
      IDGEN2 = MGL
      IXLON2 = MLON
      ITYP2  = 1
      ZSLAP2 = 1.
      ZCLOP2 = 1.
      ZSLOP2 = 0.
      ZCDIL2 = 1.

      ITRONC=MSMAX
      DO JGL = 1 , MGL
        INLOPA(JGL)=MLON
        INOZPA(JGL)=MSMAX
      ENDDO
      LLGARD=.TRUE.
      CALL SUGAW(NULOUT,1,MGL,ZSINLA,DLSINLA,ZW)

!   Define output frame, open output file and define its date

      CALL FACADE(CLWRIT,ITYP2,ZSLAP2,ZCLOP2,ZSLOP2,ZCDIL2,ITRONC,
     &            IDGL2,IXLON2,INLOPA,INOZPA,ZSINLA,NKVERT,VP00,QVALH,
     &            QVBH,LLGARD)

      INBARI=0
      CALL FAITOU(IREP,NULUSR1,.TRUE.,CLNOMG,'NEW',.TRUE.,
     &            .TRUE.,2,1,INBARI,CLWRIT)

      IDATEF(1)=NCCAA(NINDAT)
      IDATEF(2)=NMM(NINDAT)
      IDATEF(3)=NDD(NINDAT)
      IDATEF(4)=NCTH(NSSSSS)
      IDATEF(5)=(NSSSSS-IDATEF(4)*3600)/60
      IDATEF(6)=1
      IDATEF(7:11)=0
      CALL FANDAR(IREP,NULUSR1,IDATEF)

!        Preparation of interpolation

!     Input geometry

      IDGL1  = NDGL
      IDGSA1 = NDGSA
      IDGEN1 = NDGEN
      IXLON1 = NDLON
      ITYP1  = NSTTYP
      ZSLAP1 = RMUCEN
      ZCLOP1 = COS(RLOCEN)
      ZSLOP1 = SIN(RLOCEN)
      ZCDIL1 = RSTRET
      WRITE(NULOUT,*) 'RLOCEN : ',RLOCEN*180./RPI
      WRITE(NULOUT,*) 'RMUCEN : ',ASIN(RMUCEN)*180./RPI
      WRITE(NULOUT,*) 'RSTRET : ',RSTRET

      ILEN = IDGL2*IXLON2
!     WRITE(NULOUT,*) 'Debut de CORDON ! ILEN = ',ILEN

      CALL CORDON(IDGL1,IDGSA1,IDGEN1,IXLON1,NLOEN,RLATI,
     &            ITYP1,ZSLAP1,ZCLOP1,ZSLOP1,ZCDIL1,
     &            IDGL2,IDGSA2,IDGEN2,IXLON2,INLOPA,ZSINLA,
     &            ITYP2,ZSLAP2,ZCLOP2,ZSLOP2,ZCDIL2,
     &            ZLAT,ZLONG,ILEN)

!     WRITE(NULOUT,*) 'Fin de CORDON ! ILEN = ',ILEN

      WRITE(NULOUT,*) '  '

!      Preparation generale pour HORIBL

      DO JGL = 1 , NDGL
        DO JLON = 1 , NLOEN(JGL)
          ZTSIN(JLON,JGL)=273.
          ZLSMIN(JLON,JGL)=1.
        ENDDO
      ENDDO
      DO JGL = 1 , MGL
        DO JLON = 1 , MLON
          ZTSOUT(JLON,JGL)=273.
          ZLSMOUT(JLON,JGL)=1.
        ENDDO
      ENDDO
      ILSIM=0
      IBINL=0
      IVEKT=0

!*    4.1.  Interpolation de XPOHUR XPOHUD et XRNU

!       ILAT est l'indice de la latitude la plus proche.
!       Calcul par GPPRE des niveaux pressions de la verticale de reference
!       ou calculer les ecart-types.

      DO JLEV = 0 , NKVERT
        ZVAH(JLEV) = QVALH(JLEV)*VP00
      ENDDO
      DO JLA = 1 , NDGL
        DO JLO = 1 , NLOEN(JLA)
          ILAT=NINT(RDEGREES*ASIN(GEMU(JLO+NSTAGP(JLA)))) / 10
          DO JLEV = 1 , JPNVS
            ZHUR(JLEV)=XPOHUR(ILAT,JLEV)
            ZHUD(JLEV)=XPOHUD(ILAT,JLEV)
            ZHZ(JLEV) =XPOHZ(ILAT,JLEV)
            ZNU(JLEV) =XRNU(ILAT,JLEV)
          ENDDO
!    NB cela fait que les data sont en niveaux sigma variable avec VAH et VBH !
          ZPRESI(NKVERT)=VP00
          CALL GPPRE(1, 1, 1, NKVERT, ZVAH, QVBH, ZPRESI, ZPRESG)
          CALL CAVERT(NKVERT,ZPOZ,ZPOHUR,ZPOHUD,ZRNU,ZPRESG,JLA,JLO
     &               ,ZHZ,ZHUR,ZHUD,ZNU)
        ENDDO
      ENDDO

!*    4.2.  Calcul de ZSIGD et ZSIGV et ZSIGHU

      DO JLEV = 1 , NKVERT

        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            ZNU2P1=ZRNU(JLEV,JLON,JGL)**2 +1.
            ZSIGD(JLON,JGL)=2.*ZRNU(JLEV,JLON,JGL)*
     &                         RCAPER(2,JLEV,NSTAGP(JGL)+JLON)
     &                     /(ZPOHUD(JLEV,JLON,JGL)*SQRT(ZNU2P1))
            ZSIGV(JLON,JGL)=2.*RCAPER(2,JLEV,NSTAGP(JGL)+JLON)
     &                     /(ZPOHUR(JLEV,JLON,JGL)*SQRT(ZNU2P1))
          ENDDO
        ENDDO
      ENDDO

!   Main loop of routine

      DO JJ = 1 , NKVERT

        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            ZIN(JLON,JGL)=RCAPER(1,JJ,NSTAGP(JGL)+JLON)
          ENDDO
        ENDDO
        CALL HORIBL(ZIN,NDLON,NDGL,NDGSA,NDGEN,
     &              NLOEN,RMU,ZTSIN,ZLSMIN,ZTSOUT,
     &              ZLSMOUT,ILSIM,IBINL,IVEKT,ZAROUT,
     &              ZLAT,ZLONG,ILEN)
        CALL FAIENC(IREP,NULUSR1,'S',JJ,'ETA.T       ',ZAROUT ,.FALSE.)
        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            ZIN(JLON,JGL)=ZSIGV(JLON,JGL)
          ENDDO
        ENDDO
        CALL HORIBL(ZIN,NDLON,NDGL,NDGSA,NDGEN,
     &              NLOEN,RMU,ZTSIN,ZLSMIN,ZTSOUT,
     &              ZLSMOUT,ILSIM,IBINL,IVEKT,ZAROUT,
     &              ZLAT,ZLONG,ILEN)
        CALL FAIENC(IREP,NULUSR1,'S',JJ,'ETA.VOR     ',ZAROUT  ,.FALSE.)
        DO JGL = 1 , NDGL
          DO JLON = 1 , NLOEN(JGL)
            ZIN(JLON,JGL)=ZSIGD(JLON,JGL)
          ENDDO
        ENDDO
        CALL HORIBL(ZIN,NDLON,NDGL,NDGSA,NDGEN,
     &              NLOEN,RMU,ZTSIN,ZLSMIN,ZTSOUT,
     &              ZLSMOUT,ILSIM,IBINL,IVEKT,ZAROUT,
     &              ZLAT,ZLONG,ILEN)
        CALL FAIENC(IREP,NULUSR1,'S',JJ,'ETA.DIV     ',ZAROUT,.FALSE.)

      ENDDO

      IBUF=NCOC*NVOC+NCSS*NVSO+NCSV*NVEG+NCSN*NVSC+NVSG+NVRS+
     &     NCWV*NVWV+NCXP*NVXP+NVXP2+1
      IFLD=1
      CALL EXTGPF(IFLD,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &            GPPBUF,NLENGPPB,NSTAGPPB,NFLDPTP,IBUF,
     &            NPCKFGP,NEXPBGP,ZTAB)
      INDEX=0
      DO JGL = 1 , NDGL
        DO JLON = 1 , NLOEN(JGL)
          INDEX=INDEX+1
          ZIN(JLON,JGL)=ZTAB(INDEX)
        ENDDO
      ENDDO
      CALL HORIBL(ZIN,NDLON,NDGL,NDGSA,NDGEN,
     &            NLOEN,RMU,ZTSIN,ZLSMIN,ZTSOUT,
     &            ZLSMOUT,ILSIM,IBINL,IVEKT,ZAROUT,
     &            ZLAT,ZLONG,ILEN)
      CALL FAIENC(IREP,NULUSR1,'SURF',1,'ETA.PS      ',ZAROUT ,.FALSE.)

      WRITE(NULOUT,*) 'This is the end ... (my only friend the end ...)'

      CALL FAIRME(IREP,NULUSR1,'UNKNOWN')

      CALL USER_CLOCK(PTOTAL_CP=ZTT2)
      WRITE(NULOUT,*) '  '
      WRITE(NULOUT,*) 'Temps passe dans SUPMP0 : ',ZTT2 - ZTT1
      WRITE(NULOUT,*) '  '

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUPMP0
