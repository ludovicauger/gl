SUBROUTINE TEFF_SUB (cmem_var, TSURF, TDEEP)

!---------------------------------------------------------------------------
! Models to parameterize the effective temperature for microwave observations, 
! using a surface and a deep soil temperature.
! CITEFF  =    Tsoil: teff = tsoil1

!              Choudhury:  Choudhury et al., 1982
!   Reference :
!   Choudhury, B., T. Schmugge, and T. Mo (1982), A parameterization of effective 
!    soil temperature for microwave emission, J. Geophys. Res., 87, 1301–1304

!              2) Wigneron et al., 2001
!   Reference :
!   Wigneron, J.-P., L. Laguerre, and Y. Kerr (2001), A simple parmeterization 
!    of the L-band microwave emission from rough agricultural soils, IEEE Trans. 
!    Geosci. Remote. Sens., 39, 1697–1707.

!              3) Holmes et al., 2006
! Reference :
!   Holmes, T. R. H., P. de Rosnay, R. de Jeu, R. J.-P. Wigneron, Y. Kerr, J.-C. 
!    Calvet, M. J. Escorihuela, K. Saleh, and F. Lemaître (2006), A new 
!    parameterization of the effective !temperature for L band radiometry, 
!    Geophys. Res. Lett., 33, L07405, doi:10.1029/2006GL025724.

! Input Variables :
!   Tsurf: Surface Temperature, e.g. at 1-5cm (K)
!   Tdeep : Deep Temperature, e.g. at 50-100cm (K)
!   C : fitting parameter (m/m)
!---------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM,JPRB
USE YOMLUN   , ONLY : NULOUT
USE YOMCMEMPAR, ONLY : CITEFF, lamcm, tfreeze, LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMSOIL, ONLY : T_EFF, tc, wc1, wc, w0, bw, eps, eps0, bh, alpha, wp, ef
!USE YOMCMEMFIELDS, ONLY : fteffC, JJ, fWP, falpha

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

!INTEGER(KIND=JPIM) :: medium
COMPLEX(KIND=JPRB) :: medium
REAL(KIND = JPRB) :: tsurf
REAL(KIND = JPRB) :: tdeep
REAL(KIND = JPRB) :: CC 
REAL(KIND = JPRB) :: frostfrac

! Local variables (structure type) : ****************************************
  REAL(KIND = JPRB) :: t_eff (2)
  REAL(KIND = JPRB) :: tc
  REAL(KIND = JPRB) :: wc1
  REAL(KIND = JPRB) :: wc
  REAL(KIND = JPRB) :: w0 
  REAL(KIND = JPRB) :: bw
  REAL(KIND = JPRB) :: eps0
  COMPLEX(KIND=JPRB) :: eps
  REAL(KIND = JPRB) :: bh
  REAL(KIND = JPRB) :: alpha
  REAL(KIND = JPRB) :: wp
  COMPLEX(KIND=JPRB) :: ef
  REAL(KIND = JPRB),POINTER :: fteffC (:,:)
  INTEGER(KIND = JPIM)      :: JJ
  REAL(KIND = JPRB),POINTER :: fWP (:)
  REAL(KIND = JPRB),POINTER :: falpha (:)
  REAL(KIND = JPRB) :: p

#include "dielsoil_sub.h"

!---------------------------------------------------------------------------
! 0.0 Define local variables:
!----------------------------
    t_eff (:) = cmem_var % soils % t_eff (:)
           tc = cmem_var % soils % tc
          wc1 = cmem_var % soils % wc1
           wc = cmem_var % soils % wc
           w0 = cmem_var % soils % w0
           bw = cmem_var % soils % bw
         eps0 = cmem_var % soils % eps0
           bh = cmem_var % soils % bh
        alpha = cmem_var % soils % alpha
           wp = cmem_var % soils % wp
           ef = cmem_var % soils % ef
       fteffC => cmem_var % fteffC
           JJ =  cmem_var % JJ
          fWP => cmem_var % fWP 
       falpha => cmem_var % falpha
            p = cmem_var % soils % p

SELECT CASE (CITEFF)

  CASE ( 'Choudhury' )
    IF ( lamcm < 4.4 )  THEN
      CC = 0.802
    ELSEIF ( lamcm < 8.5 ) THEN
      CC = 0.667
    ELSEIF ( lamcm < 16. ) THEN
      CC = 0.480
    ELSEIF ( lamcm < 35. ) THEN
      CC = 0.246
    ELSE 
      CC = 0.084
    ENDIF
  
  CASE ( 'Wigneron' )
    CC = (wc1/w0)**bw
    IF ( CC==0 ) CC=0.001
  
  CASE ( 'Holmes' )
     tc = tsurf - tfreeze
     wc = wc1
     wp = fWP(JJ)
     alpha = falpha(JJ)
     medium = (0,0)  ! teff calibrated with permittivity of saline water

     cmem_var % soils % wp = wp
     cmem_var % soils % wc = wc
     cmem_var % soils % alpha = alpha
     CALL dielwang (cmem_var,medium)
       ! Retrieve the computed dielectric constant value from structure variable
    alpha = cmem_var % soils % alpha
        wc = cmem_var % soils % wc
        wp = cmem_var % soils % wp 

     ! parameterization does not take conductivity loss into account 
     ! remove loss factor from imaginary part
     eps=eps - (0.,1.) * alpha * wc**2
       ! frozen soil influence
     IF (tc < -5.) THEN ! frozen soil
       frostfrac = 1.
     ELSEIF (tc < -0.5) THEN
       frostfrac = 0.5
     ELSE 
       frostfrac = 0.
     ENDIF
     eps = eps * (1.-frostfrac) + ef * frostfrac 
    CC = ( ( aimag(eps) / real(eps) ) /eps0 )**bh

ENDSELECT

t_eff(1) = tdeep + (tsurf-tdeep)*CC

IF (LGPRINT) WRITE(NULOUT,*) '--- TEFF:',t_eff(1)

fteffC(JJ,1)=CC
fteffC(JJ,2)=t_eff(1)

! Return local value to structure-type:
!----------------------------
 cmem_var % soils % t_eff (:) = t_eff (:)


END SUBROUTINE TEFF_SUB
