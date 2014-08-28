c Library:ver $RCSfile: gpocom.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: gpocom.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:38:00  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      SUBROUTINE GPOCOM(FIS,PS,T,Q,FI,AH,BH,
     X                  NLON,NLAT,NLEV,TOPLEV)
C
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
C
C--------------------------------------------------------------------
C
      INTEGER(KIND=jpim) NLON,NLAT,NLEV,TOPLEV
      REAL(KIND=jprb) 
     X          FIS(NLON*NLAT),
     X           PS(NLON*NLAT), 
     X            T(NLON*NLAT,TOPLEV:NLEV),
     X            Q(NLON*NLAT,TOPLEV:NLEV),
     X           FI(NLON*NLAT,TOPLEV:NLEV+1),
     X           ah(nlev+1),
     X           bh(nlev+1)
C
C-----------------------------------------------------------------------
C
      INTEGER(KIND=jpim) KHOR,KLEV
      REAL(KIND=jprb) RAIR,EPSILO,ZTV,ZEPSM1,zphp,zphm
C
C-----------------------------------------------------------------------
C
C*     1.0 INITIALIZATION
C
      EPSILO = 0.622_jprb
      RAIR   = 287.04_jprb
      ZEPSM1 = 1._jprb/EPSILO - 1._jprb
C
C-----------------------------------------------------------------------
C
C*     2.0 SURFACE VALUE OF GEOPOTENTIAL
C
      DO KHOR=1,nlon*nlat
         FI(KHOR,NLEV+1) = FIS(KHOR)
      END DO
C
C-----------------------------------------------------------------------
C
C*      3.0   LAYER BY LAYER SUMMATION
C
      DO KLEV=NLEV,TOPLEV,-1
c
         DO KHOR=1,nlon*nlat
c
            ZTV=(1._jprb+ZEPSM1*Q(KHOR,KLEV))*T(KHOR,KLEV)
            zphp = ah(klev+1)  + bh(klev+1)*ps(khor)
            zphm = ah(klev)    + bh(klev)  *ps(khor)
            FI(KHOR,KLEV) = FI(KHOR,KLEV+1) +
     X             LOG(zphp/zphm)*rair*ztv
c
         end do
c
      end do
c
C-----------------------------------------------------------------------
C
      RETURN
C
      END
