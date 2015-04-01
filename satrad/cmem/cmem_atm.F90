SUBROUTINE CMEM_ATM (cmem_var, kproma)

! Purpose :
! -------
! Compute Atmospheric contribution to the microwave emission
   
! Interface :
! ---------

! Method :
! ------
! Externals :
! ---------

! Internal variables
! ------------------
! Authors :
!     Patricia de Rosnay    Feb 2008, January 2009
!     Joaquin Munoz Sabater Dec 2009 --> IFS interface 
!                           (Liebe and Ulaby not totally implemented)
!------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMLUN , ONLY : NULOUT

USE YOMCMEMTYPES
USE YOMCMEMPAR, ONLY : CIATM, LGPRINT,nobs_atm
!USE YOMCMEMFIELDS, ONLY: N, JJ, ftair, ftau_atm, ftb_au,ftb_ad
!USE YOMCMEMATM, ONLY : fZ, fs_tatm,fs_spres,fs_R,t_atm,p_atm,z_atm,r_atm,rh_atm &
!                     & ,tb_au,tb_ad,tau_atm,tair,spres, twv,to2,Z


IMPLICIT NONE
INTEGER(KIND=JPIM) :: i, N

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var
INTEGER(KIND=JPIM), INTENT(IN)     :: kproma

! Local variables (structure type) : ****************************************
! Atmosphere
   REAL(KIND = JPRB),POINTER :: fZ (:)
   REAL(KIND = JPRB),POINTER :: fs_tatm (:,:)
   REAL(KIND = JPRB),POINTER :: fs_spres (:)
   REAL(KIND = JPRB),POINTER :: fs_R (:,:)
   REAL(KIND = JPRB),POINTER :: t_atm (:)
   REAL(KIND = JPRB),POINTER :: z_atm (:)
   REAL(KIND = JPRB),POINTER :: p_atm (:)
   REAL(KIND = JPRB),POINTER :: r_atm (:)
   REAL(KIND = JPRB),POINTER :: rh_atm (:)
   REAL(KIND = JPRB) :: tb_au
   REAL(KIND = JPRB) :: tb_ad
   REAL(KIND = JPRB) :: tau_atm
   REAL(KIND = JPRB) :: tair
   REAL(KIND = JPRB) :: spres
   REAL(KIND = JPRB) :: twv
   REAL(KIND = JPRB) :: to2
   REAL(KIND = JPRB) :: Z
! Aux fields
   INTEGER(KIND = JPIM)      :: JJ
   REAL(KIND = JPRB),POINTER :: ftair (:) 
   REAL(KIND = JPRB),POINTER :: ftau_atm (:)  
   REAL(KIND = JPRB),POINTER :: ftb_au (:)  
   REAL(KIND = JPRB),POINTER :: ftb_ad (:)  

#include "atm_sub.h"
!#include "ec_p60l.h"
!#include "atmliebe.h"

!------------------------------------------------------------------------------
! 0.0 Define local variables:
!----------------------------
!Atmosphere
          fZ => cmem_var % atmos % fZ
     fs_tatm => cmem_var % atmos % fs_tatm 
    fs_spres => cmem_var % atmos % fs_spres
        fs_R => cmem_var % atmos % fs_R
       t_atm => cmem_var % atmos % t_atm 
       z_atm => cmem_var % atmos % z_atm 
       p_atm => cmem_var % atmos % p_atm 
       r_atm => cmem_var % atmos % r_atm 
      rh_atm => cmem_var % atmos % rh_atm 
        tb_au = cmem_var % atmos % tb_au
        tb_ad = cmem_var % atmos % tb_ad
      tau_atm = cmem_var % atmos % tau_atm
         tair = cmem_var % atmos % tair
        spres = cmem_var % atmos % spres
          twv = cmem_var % atmos % twv
          to2 = cmem_var % atmos % to2
            Z = cmem_var % atmos % Z
           JJ =  cmem_var % JJ
        ftair => cmem_var % ftair
     ftau_atm => cmem_var % ftau_atm  
       ftb_au => cmem_var % ftb_au  
       ftb_ad => cmem_var % ftb_ad  

!
  N = kproma  ! Active observations

  DO JJ = 1, N
    
    tau_atm = 0._JPRB
    tb_au = 0._JPRB
    tb_ad = 0._JPRB
    tair = ftair (JJ)

    ! Get information of the JJ profile used within CIATM
    cmem_var % JJ = JJ

    SELECT CASE (CIATM)

      CASE ( 'Pellarin' )
        
        Z = fZ(JJ)
         ! Return local value to structure-type for call:
          cmem_var % atmos % tair = tair
          cmem_var % atmos % Z = Z 
          cmem_var % atmos % tau_atm = tau_atm 
          cmem_var % atmos % tb_ad = tb_ad
          cmem_var % atmos % tb_au = tb_au 

        CALL ATMPELLARIN (cmem_var)
         ! Redefine to recover computed local value
           tb_au = cmem_var % atmos % tb_au
           tb_ad = cmem_var % atmos % tb_ad
         tau_atm = cmem_var % atmos % tau_atm


      CASE ( 'Liebe' )

        DO i = 1, nobs_atm
          t_atm(i) = fs_tatm(JJ,i)
          rh_atm(i) = fs_R(JJ,i)
          !z_atm(i) = 5._JPRB + REAL(i-1.,JPRB) * 100._JPRB
        ENDDO

        ! surface pressure to pressure profile
        spres = 2.716_JPRB ** (fs_spres(JJ))
        CALL ec_p60l
        twv = 1._JPRB
        to2 = 1._JPRB
         ! CALL ATMLIEBE


     ! CASE ( 'Ulaby' )

        ! CALL ATMULABY

    END SELECT

    ftau_atm(JJ) = tau_atm
    ftb_au(JJ) = tb_au
    ftb_ad(JJ) = tb_ad


  ENDDO


IF (LGPRINT) WRITE(NULOUT,*) 'End of CMEM Atmospheric Module'

! Return local value to structure-type:
!----------------------------
  cmem_var % atmos % tair = tair
  cmem_var % atmos % Z = Z 
!  cmem_var % atmos % t_sky = t_sky 
  cmem_var % atmos % tau_atm = tau_atm 
  cmem_var % atmos % tb_ad = tb_ad
  cmem_var % atmos % tb_au = tb_au 
       
END SUBROUTINE CMEM_ATM

