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
      INTEGER, PARAMETER :: JPI_9 = SELECTED_INT_KIND(9)
      INTEGER, PARAMETER :: JPR_13= SELECTED_REAL_KIND(13,300)

      INTEGER(KIND=JPI_9) NLON,NLAT,NLEV
      REAL(KIND=JPR_13) Q(NLON,NLAT,NLEV),RH(NLON,NLAT,NLEV),
     X     T(NLON,NLAT,NLEV),PS(NLON,NLAT)
      REAL(KIND=JPR_13) AFULL(NLEV), BFULL(NLEV)
C
C-----------------------------------------------------------------
c
      real(KIND=JPR_13) xndegr
      integer(KIND=JPI_9) nstart,nstop
c
      parameter (xndegr=100._JPR_13,nstart=1316,nstop=37316)
c
      real(KIND=JPR_13) estab,destab,estab_water
c
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),
     x              estab_water(nstart:nstop)
c
c--------------------------------------------------------------------
c
      real(KIND=JPR_13) esat,esat_water,desdt,tt
c
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
C
C-----------------------------------------------------------------
C
C     LOCAL VARIABLES
C
      INTEGER(KIND=JPI_9) II,JJ,KLEV
      REAL(KIND=JPR_13) EPSILO,ZEPSI,ZPP,ZES
C
C-----------------------------------------------------------------
C
      EPSILO = 0.622_JPR_13
      ZEPSI = EPSILO
C
      DO  KLEV=1,NLEV
        DO  II=1,NLON
          DO  JJ=1,NLAT
C
            ZPP = AFULL(KLEV) + PS(II,JJ)*BFULL(KLEV)
            ZES = ESAT_WATER( T(II,JJ,KLEV) )
C
            RH(II,JJ,KLEV) = ZPP*Q(II,JJ,KLEV)/(ZEPSI*ZES)
C
            IF( RH(II,JJ,KLEV).LT.0._JPR_13 ) RH(II,JJ,KLEV) = 0._JPR_13
C
          end do
        end do
c
      end do

      RH=RH * 100.0_JPR_13
c
C-------------------------------------------------------------------
C
      RETURN
      END
