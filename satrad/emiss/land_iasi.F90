SUBROUTINE LAND_IASI(PLAT,PLON,PE_IASI)

! ROUTINE.
! --------
!    LAND_IASI

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     INTERPOLATE SURFACE EMISSIVITY FROM AN ATLAS

! INPUT.
! ------
!     
!     PLAT - observation latitude
!     PLON - observation longitude

! OUTPUT.
! -------
!     E_IASI- surface emissivity     

! F Karbou, N Bormann   09/05/07 : to caclucate land emissivities at mw frequencies
! should be modified according to the atlas file format
! LF Meunier            29/03/13 : Optimization (using Atlas_interpolate)
   
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
!INTF_OFF
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK   
USE YOMANCS  , ONLY : RMDI
USE YOMEMIS , ONLY  : GRID_ATLAS_IASI
USE YOMSATS  , ONLY : M__NumIASIChans, IASICHAN
       
!INTF_ON
IMPLICIT NONE
      
REAL(KIND=JPRB), INTENT(IN)   :: PLAT
REAL(KIND=JPRB), INTENT(IN)   :: PLON
REAL(KIND=JPRB), INTENT(OUT)  :: PE_IASI(:)
!INTF_END

INTEGER(KIND=JPIM)  :: indice, imin_index, IERR
INTEGER(KIND=jpim), PARAMETER :: numpcs=6
INTEGER(KIND=jpim), PARAMETER :: hngpnts=10
INTEGER(KIND=jpim), PARAMETER :: numwave=416
INTEGER(KIND=JPIM)  :: KCHAN, Ki,Kk
INTEGER(KIND=JPIM)  :: ind_mindist(M__NumIASIChans)
REAL(KIND=JPRB)     :: Zinstr_wavenum,dwvnum1,dwvnum2,dwvsum,Zdistance,ZdistMin
REAL(KIND=JPRB)     :: ZCOEF_IASI(1+numpcs)
REAL(KIND=JPRB)     :: ZPCM(numwave),Zhsr_wavenum(numwave), Zdist(numwave)
REAL(KIND=JPRB)     :: ZPCM_INT(M__NumIASIChans),ZPCU_INT(numpcs,M__NumIASIChans)
REAL(KIND=JPRB)     :: ZPCU(numpcs,numwave)
REAL(KIND=JPRB)     :: Zmindist(M__NumIASIChans)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
!#include "atlas_interpolate.intfb.h"

IF (LHOOK) CALL DR_HOOK('LAND_IASI',0,ZHOOK_HANDLE)

#include "land_iasi_data.h"

DO KCHAN=1, M__NumIASIChans
  Zinstr_wavenum  = 645. + (IASICHAN(KCHAN)-1)*0.25
  
  If (Zinstr_wavenum <= Zhsr_wavenum(1)) Then
    Zpcu_int(:,KCHAN)   = Zpcu(:,1)
    Zpcm_int(KCHAN)     = Zpcm(1)
  Else If (Zinstr_wavenum >= Zhsr_wavenum(numwave)) Then
    Zpcu_int(:,KCHAN)   = Zpcu(:,numwave)
    Zpcm_int(KCHAN)     = Zpcm(numwave)
  ELSE

    Zmindist(KCHAN) = 100._JPRB
    ind_mindist(KCHAN) = 100000_jpim

    Do Kk = 1, numwave

      ! calculate distances between the instr freq and hsr emissivities
      Zdist(Kk) = abs( Zinstr_wavenum - Zhsr_wavenum(Kk) )

      ! finding the closest frequency from the hsr emissivity
      If( Zdist(Kk) <=  Zmindist(KCHAN) ) Then

        Zmindist(KCHAN) = Zdist(Kk)
        ind_mindist(KCHAN) = Kk

      End If
    End do

  !--------------------------------
  ! Interpolate values
  !--------------------------------

  ! Bilinear mean of the two closest spectral points

    kI = 1

    If ( Zinstr_wavenum <= Zhsr_wavenum(ind_mindist(KCHAN) )) kI = -1

    dwvnum1 = Zdist( ind_mindist(KCHAN) )
    dwvnum2 = Zdist( ind_mindist(KCHAN) + kI )
    dwvsum = dwvnum1 + dwvnum2

    Zpcu_int(:,KCHAN)   = (dwvnum1 * Zpcu(:,ind_mindist(KCHAN)+kI) +&
      & dwvnum2 * Zpcu(:,ind_mindist(KCHAN))) / dwvsum
    Zpcm_int(KCHAN)     = (dwvnum1 * Zpcm(ind_mindist(KCHAN)+kI) + &
      & dwvnum2 * Zpcm(ind_mindist(KCHAN))) / dwvsum

  End If
ENDDO

!   CALL ATLAS_INTERPOLATE(PLAT,PLON,1.0_JPRB,GRID_ATLAS_IASI,ZCOEF_IASI,indice, &
!                     & imin_index)

ZdistMin = 9999.0
DO KI=1, GRID_ATLAS_IASI%n_rows
  Zdistance = SQRT((PLON-GRID_ATLAS_IASI%atlas(1,KI))**2 + &
   & (PLAT-GRID_ATLAS_IASI%atlas(2,KI))**2)
  IF (Zdistance < ZdistMin) THEN
    ZdistMin = Zdistance
    ZCOEF_IASI(1:7) = GRID_ATLAS_IASI%atlas(3:9,KI)
  ENDIF
ENDDO

IF (ZdistMin > 3) THEN
  PE_IASI(:)=-1.*ZdistMin
ELSE
  DO KCHAN=1, M__NumIASIChans
    PE_IASI(KCHAN) = SUM(ZCOEF_IASI(2:7)*ZPCU_INT(1:numpcs,KCHAN)) + ZPCM_INT(KCHAN)
  ENDDO
ENDIF

!IF (indice > 0) THEN
!
!  DO KCHAN=1, M__NumIASIChans
!    PE_IASI(KCHAN) = SUM(ZCOEF_IASI(2:7)*ZPCU_INT(1:numpcs,KCHAN)) + ZPCM_INT(KCHAN)
!  ENDDO
!
!ELSE
!
!  PE_IASI(:)=-0.95005
!
!ENDIF

IF (LHOOK) CALL DR_HOOK('LAND_IASI',1,ZHOOK_HANDLE)

END SUBROUTINE LAND_IASI
