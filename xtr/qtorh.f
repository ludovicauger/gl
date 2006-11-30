c Library:ver $RCSfile: qtorh.F,v $, $Revision: 3.3 $ 
c checked in by $Author: ksm $ at $Date: 2001/03/07 07:34:00 $ 
c $State: Exp $, $Locker:  $ 
c $Log: qtorh.F,v $
c Revision 3.3  2001/03/07 07:34:00  ksm
c NG: Inconsitancy with VAR code corrected.
c
c Revision 3.2  1999/11/03 10:43:05  ksm
c NG+LB: esat_water inserted.
c
c Revision 3.1  1999/09/21 12:38:07  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      SUBROUTINE QTORH(Q,RH,T,PS,AFULL,BFULL,NLON,NLAT,NLEV)
C
      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
      INTEGER NLON,NLAT,NLEV
      REAL Q(NLON*NLAT,NLEV),RH(NLON*NLAT,NLEV),
     X     T(NLON*NLAT,NLEV),PS(NLON*NLAT)
      REAL AFULL(NLEV), BFULL(NLEV)
C
C-----------------------------------------------------------------
c
      real xndegr
      integer nstart,nstop
c
      parameter (xndegr=100.,nstart=1316,nstop=37316)
c
      real estab,destab,estab_water
c
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),
     x              estab_water(nstart:nstop)
c
c--------------------------------------------------------------------
c
      real esat,esat_water,desdt,tt
c
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
C
C-----------------------------------------------------------------
C
C     LOCAL VARIABLES
C
      INTEGER KHOR,NHOR,KLEV
      REAL EPSILO,ZEPSI,ZPP,ZES
C
C-----------------------------------------------------------------
C
      NHOR  = NLON*NLAT
      EPSILO = 0.622
      ZEPSI = EPSILO
C
      DO  KLEV=1,NLEV
         DO  KHOR=1,NHOR
C
            ZPP = AFULL(KLEV) + PS(KHOR)*BFULL(KLEV)
            ZES = ESAT_WATER( T(KHOR,KLEV) )
C
            RH(KHOR,KLEV) = ZPP*Q(KHOR,KLEV)/(ZEPSI*ZES)
C
            IF( RH(KHOR,KLEV).LT.0. ) RH(KHOR,KLEV) = 0.
C
         end do
c
      end do
c
C-------------------------------------------------------------------
C
      RETURN
      END
