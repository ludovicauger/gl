SUBROUTINE FLTBGERR

!*** *FLTBGERR*

!   Purpose.
!   --------
!      To apply a spectral filter to the standard deviations of
!      background error. This removes much of the random noise produced
!      by the randomization method.

!   Interface.
!   ----------

!      CALL ADVSIGA

!   Externals.
!   ----------

!   Reference.
!   ----------

!   Author.
!   -------
!    Mike Fisher *ECMWF*
!    Original   97-05-19

!   Modifications.
!   --------------
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!    G. Desroziers 16-Mar-2006 Enable sigmab filtering for radiances if LECMWF=.F.
!    L. Berre      19-Oct-2011 Enable printing of average sigmab profiles on globe and lat. bands
!    T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLAP   , ONLY : YRLAP
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM_NB
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LECMWF
USE YOMVAR   , ONLY : NOANEF, NBGTRUNC, LBACKGE, LWRISB_VPROF
USE YOMANEB  , ONLY : ANEBUF, NANEBRAD, &
 & NANEBRH2, NANEBU10, NANEBV10, NANEBT2, NANERADS, &
 & NANEBVO, NANEBT, NANEBSP, NANEBQ, NANEBU, NANEBV
USE YOMLUN   , ONLY : NULOUT

!-----------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=30) ::  clfile
CHARACTER(LEN=14) ::  clfmt

REAL(KIND=JPRB) :: zane(YRDIM%NPROMA,NOANEF),zspec(NOANEF,YRDIM%NSPEC2),zreel(YRGEM%NGPTOT,NOANEF)
REAL(KIND=JPRB) :: zspec_noet(NOANEF,YRDIM%NSPEC2),zreel_noet(YRGEM%NGPTOT,NOANEF)
REAL(KIND=JPRB) :: zspec_trop(NOANEF,YRDIM%NSPEC2),zreel_trop(YRGEM%NGPTOT,NOANEF)
REAL(KIND=JPRB) :: zspec_soet(NOANEF,YRDIM%NSPEC2),zreel_soet(YRGEM%NGPTOT,NOANEF)

INTEGER(KIND=JPIM) :: iendc,im,inm,istc,j,jir,jk,jkglo,jmloc,jn

REAL(KIND=JPRB) :: zfilt,zlat_tropn,zlat_trops
REAL(KIND=JPRB) :: zsurf_noet,zsurf_soet,zsurf_trop
REAL(KIND=JPRB) :: zsurf_tropn,zsurf_trops
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "reespe.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "speree.intfb.h"

!-----------------------------------------------------------------------

!--- copy analysis errors into zreel

IF (LHOOK) CALL DR_HOOK('FLTBGERR',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, NSPEC2=>YRDIM%NSPEC2, &
 & NUMP=>YRDIM%NUMP, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0)
MESSP_LOOP_1 : do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  call SC2RDG (ANEBUF,jkglo,istc,iendc,zane)

  do j=1,NOANEF
    do jk=istc,iendc
      zreel(jk+jkglo-1,j) = zane(jk,j)
    enddo
  enddo
enddo MESSP_LOOP_1

!--- transform to spectral space (for filtering)

zspec(:,:) = 0.0_JPRB   ! Protection for NPRGPEW > 1
call REESPE (NOANEF,NOANEF,zspec,zreel)

!--- before filtering :
!--- optionally write spectral coefficient of wn (im,jn)=(0,0)
!--- for knowledge about horizontally averaged variances 
!--- on the globe and on 3 latitude bands
!--- (e.g. for ensemble inflation calculations)

IF (LWRISB_VPROF) THEN

  ! define latitude band limits
  zlat_tropn=25._JPRB
  zlat_trops=-25._JPRB

  ! calculate spherical surface proportion of each latitude band
  zsurf_tropn=(cos(RPI/2._JPRB-abs(zlat_tropn)*RPI/180._JPRB))/2._JPRB
  zsurf_trops=(cos(RPI/2._JPRB-abs(zlat_trops)*RPI/180._JPRB))/2._JPRB
  zsurf_trop=zsurf_tropn+zsurf_trops
  zsurf_noet=0.5_JPRB-zsurf_tropn
  zsurf_soet=0.5_JPRB-zsurf_trops
  write(nulout,*)'zsurf_noet=',zsurf_noet
  write(nulout,*)'zsurf_trop=',zsurf_trop
  write(nulout,*)'zsurf_soet=',zsurf_soet

  do jkglo=1,NGPTOT,NPROMA
    istc=1
    iendc=min(NPROMA,NGPTOT-jkglo+1)
    do j=1,NOANEF
      do jk=istc,iendc
        if (YRGSGEOM_NB%GELAT(jk+jkglo-1)>(zlat_tropn*RPI/180._JPRB)) then
           zreel_noet(jk+jkglo-1,j)=zreel(jk+jkglo-1,j)
           zreel_trop(jk+jkglo-1,j)=0._JPRB
           zreel_soet(jk+jkglo-1,j)=0._JPRB
        elseif (YRGSGEOM_NB%GELAT(jk+jkglo-1)<(zlat_trops*RPI/180._JPRB)) then
           zreel_noet(jk+jkglo-1,j)=0._JPRB
           zreel_trop(jk+jkglo-1,j)=0._JPRB
           zreel_soet(jk+jkglo-1,j)=zreel(jk+jkglo-1,j)
        else
           zreel_noet(jk+jkglo-1,j)=0._JPRB
           zreel_trop(jk+jkglo-1,j)=zreel(jk+jkglo-1,j)
           zreel_soet(jk+jkglo-1,j)=0._JPRB
        endif
      enddo
    enddo
  enddo

  zspec_noet(:,:) = 0.0_JPRB   ! Protection for NPRGPEW > 1
  call REESPE (NOANEF,NOANEF,zspec_noet,zreel_noet)

  zspec_trop(:,:) = 0.0_JPRB   ! Protection for NPRGPEW > 1
  call REESPE (NOANEF,NOANEF,zspec_trop,zreel_trop)

  zspec_soet(:,:) = 0.0_JPRB   ! Protection for NPRGPEW > 1
  call REESPE (NOANEF,NOANEF,zspec_soet,zreel_soet)

  IF (LBACKGE) THEN
    clfile='std_eb_profile_bgevecs'
  ELSE
    clfile='std_eb_profile_bgvecs'
  ENDIF

  clfmt='(4(E22.15,2X))'

  OPEN(UNIT=60,FILE=TRIM(clfile),FORM='FORMATTED')
  DO jmloc=1,NUMP
    im=MYMS(jmloc)
    IF (im==0) THEN
      inm=NASM0(im)
      WRITE(60,*) "Vor std deviations : globe, noet, trop, soet"
      DO j=1,NFLEVG
        WRITE(60,clfmt) SQRT(  zspec(NANEBVO+j,inm)), &
 &                  SQRT(zspec_noet(NANEBVO+j,inm)/zsurf_noet), &
 &                  SQRT(zspec_trop(NANEBVO+j,inm)/zsurf_trop), &
 &                  SQRT(zspec_soet(NANEBVO+j,inm)/zsurf_soet)
      ENDDO
      WRITE(60,*) "T std deviations"
      DO j=1,NFLEVG
        WRITE(60,clfmt) SQRT(  zspec(NANEBT+j,inm)), &
 &                  SQRT(zspec_noet(NANEBT+j,inm)/zsurf_noet), &
 &                  SQRT(zspec_trop(NANEBT+j,inm)/zsurf_trop), &
 &                  SQRT(zspec_soet(NANEBT+j,inm)/zsurf_soet)
      ENDDO
      WRITE(60,*) "PS std deviations"
      WRITE(60,clfmt) SQRT(  zspec(NANEBSP+1,inm)), &
 &                SQRT(zspec_noet(NANEBSP+1,inm)/zsurf_noet), &
 &                SQRT(zspec_trop(NANEBSP+1,inm)/zsurf_trop), &
 &                SQRT(zspec_soet(NANEBSP+1,inm)/zsurf_soet)
      WRITE(60,*) "Q std deviations"
      DO j=1,NFLEVG
        WRITE(60,clfmt) SQRT(  zspec(NANEBQ+j,inm)), &
 &                  SQRT(zspec_noet(NANEBQ+j,inm)/zsurf_noet), &
 &                  SQRT(zspec_trop(NANEBQ+j,inm)/zsurf_trop), &
 &                  SQRT(zspec_soet(NANEBQ+j,inm)/zsurf_soet)
      ENDDO
      WRITE(60,*) "U std deviations"
      DO j=1,NFLEVG
        WRITE(60,clfmt) SQRT(  zspec(NANEBU+j,inm)), &
 &                  SQRT(zspec_noet(NANEBU+j,inm)/zsurf_noet), &
 &                  SQRT(zspec_trop(NANEBU+j,inm)/zsurf_trop), &
 &                  SQRT(zspec_soet(NANEBU+j,inm)/zsurf_soet)
      ENDDO
      WRITE(60,*) "V std deviations"
      DO j=1,NFLEVG
        WRITE(60,clfmt) SQRT(  zspec(NANEBV+j,inm)), &
 &                  SQRT(zspec_noet(NANEBV+j,inm)/zsurf_noet), &
 &                  SQRT(zspec_trop(NANEBV+j,inm)/zsurf_trop), &
 &                  SQRT(zspec_soet(NANEBV+j,inm)/zsurf_soet)
      ENDDO
    ENDIF
  ENDDO
  CLOSE(60)

ENDIF

!--- filter

DO jmloc=1,NUMP
  im=MYMS(jmloc)
  do jir=0,MIN(1,im)
    do jn=im,NSMAX
      zfilt = cos(0.5_JPRB*RPI*REAL(MIN(jn,NBGTRUNC),JPRB)/ &
       &                       REAL(NBGTRUNC,JPRB))**2
      inm  = NASM0(im)+(jn-im)*2+jir
      zspec(:,inm) = zspec(:,inm) * zfilt
    enddo
  enddo
enddo

call SPEREE (NOANEF,NOANEF,zspec,zreel)


!--- copy errors back into the analysis error buffer

MESSP_LOOP_2 : do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  call SC2RDG (ANEBUF,jkglo,istc,iendc,zane)

  DO j=1,NOANEF
    IF(j >= NANEBRAD+1.AND. j <= NANEBRAD+NANERADS .AND.LECMWF) CYCLE
    IF(ANY(j-1 == (/NANEBRH2,NANEBU10,NANEBV10,NANEBT2/))) CYCLE
    DO jk=istc,iendc
      zane(jk,j) = zreel(jk+jkglo-1,j)
    ENDDO
  ENDDO
  call SC2WRG (ANEBUF,jkglo,istc,iendc,zane)
enddo MESSP_LOOP_2

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FLTBGERR',1,ZHOOK_HANDLE)
END SUBROUTINE FLTBGERR
