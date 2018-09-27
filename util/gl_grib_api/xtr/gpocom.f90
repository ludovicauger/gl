! Library:ver $RCSfile: gpocom.F,v $, $Revision: 3.2 $
! checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $
! $State: Exp $, $Locker:  $
! $Log: gpocom.F,v $
! Revision 3.2  2000/02/24 09:46:42  ksm
! ""
!
! Revision 3.1  1999/09/21 12:38:00  hirvda
! RCS introduced in hirvda.
!

!<A NAME="header">
      SUBROUTINE GPOCOM(FIS,PS,T,Q,FI,AH,BH,                            &
     &                  NLON,NLAT,NLEV,TOPLEV)
!
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
!
!--------------------------------------------------------------------
!
      INTEGER(KIND=jpim) NLON,NLAT,NLEV,TOPLEV
      REAL(KIND=jprb)                                                   &
     &          FIS(NLON*NLAT),                                         &
     &           PS(NLON*NLAT),                                         &
     &            T(NLON*NLAT,TOPLEV:NLEV),                             &
     &            Q(NLON*NLAT,TOPLEV:NLEV),                             &
     &           FI(NLON*NLAT,TOPLEV:NLEV+1),                           &
     &           ah(nlev+1),                                            &
     &           bh(nlev+1)
!
!-----------------------------------------------------------------------
!
      INTEGER(KIND=jpim) KHOR,KLEV
      REAL(KIND=jprb) RAIR,EPSILO,ZTV,ZEPSM1,zphp,zphm
!
!-----------------------------------------------------------------------
!
!*     1.0 INITIALIZATION
!
      EPSILO = 0.622_jprb
      RAIR   = 287.04_jprb
      ZEPSM1 = 1._jprb/EPSILO - 1._jprb
!
!-----------------------------------------------------------------------
!
!*     2.0 SURFACE VALUE OF GEOPOTENTIAL
!
      DO KHOR=1,nlon*nlat
         FI(KHOR,NLEV+1) = FIS(KHOR)
      END DO
!
!-----------------------------------------------------------------------
!
!*      3.0   LAYER BY LAYER SUMMATION
!
      DO KLEV=NLEV,TOPLEV,-1
!
         DO KHOR=1,nlon*nlat
!
            ZTV=(1._jprb+ZEPSM1*Q(KHOR,KLEV))*T(KHOR,KLEV)
            zphp = ah(klev+1)  + bh(klev+1)*ps(khor)
            zphm = ah(klev)    + bh(klev)  *ps(khor)
            FI(KHOR,KLEV) = FI(KHOR,KLEV+1) +                           &
     &             LOG(zphp/zphm)*rair*ztv
!
         end do
!
      end do
!
!-----------------------------------------------------------------------
!
      RETURN
!
      END SUBROUTINE GPOCOM
