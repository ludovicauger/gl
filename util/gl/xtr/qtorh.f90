! Library:ver $RCSfile: qtorh.F,v $, $Revision: 3.3 $
! checked in by $Author: ksm $ at $Date: 2001/03/07 07:34:00 $
! $State: Exp $, $Locker:  $
! $Log: qtorh.F,v $
! Revision 3.3  2001/03/07 07:34:00  ksm
! NG: Inconsitancy with VAR code corrected.
!
! Revision 3.2  1999/11/03 10:43:05  ksm
! NG+LB: esat_water inserted.
!
! Revision 3.1  1999/09/21 12:38:07  hirvda
! RCS introduced in hirvda.
!

!<A NAME="header">
      SUBROUTINE QTORH(Q,RH,T,PS,AFULL,BFULL,NLON,NLAT,NLEV)
!
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
      INTEGER(KIND=jpim) NLON,NLAT,NLEV
      REAL(KIND=jprb) Q(NLON*NLAT,NLEV),RH(NLON*NLAT,NLEV),             &
     &     T(NLON*NLAT,NLEV),PS(NLON*NLAT)
      REAL(KIND=jprb) AFULL(NLEV), BFULL(NLEV)
!
!-----------------------------------------------------------------
!
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
!
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
!
      real(kind=jprb) estab,destab,estab_water
!
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),           &
     &              estab_water(nstart:nstop)
!
!--------------------------------------------------------------------
!
      real(kind=jprb) esat,esat_water,desdt,tt
!
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
!
!-----------------------------------------------------------------
!
!     LOCAL VARIABLES
!
      INTEGER(KIND=jpim) KHOR,NHOR,KLEV
      REAL(KIND=jprb) EPSILO,ZEPSI,ZPP,ZES
!
!-----------------------------------------------------------------
!
      NHOR  = NLON*NLAT
      EPSILO = 0.622_jprb
      ZEPSI = EPSILO
!
      DO  KLEV=1,NLEV
         DO  KHOR=1,NHOR
!
            ZPP = AFULL(KLEV) + PS(KHOR)*BFULL(KLEV)
            ZES = ESAT_WATER( T(KHOR,KLEV) )
!
            RH(KHOR,KLEV) = ZPP*Q(KHOR,KLEV)/(ZEPSI*ZES)
!
            IF( RH(KHOR,KLEV) .LT. 0._jprb ) RH(KHOR,KLEV) = 0._jprb
!
         end do
!
      end do
!
!-------------------------------------------------------------------
!
      RETURN
      END
