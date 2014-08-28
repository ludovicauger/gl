      SUBROUTINE QTORH(Q,RH,T,PS,AFULL,BFULL,
     X                 NLON,NLAT,NLEV,TOPLEV)
C
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
      INTEGER(KIND=jpim) NLON,NLAT,NLEV,TOPLEV
      REAL(KIND=jprb) Q(NLON*NLAT,TOPLEV:NLEV),
     X    RH(NLON*NLAT,TOPLEV:NLEV),
     X     T(NLON*NLAT,TOPLEV:NLEV),PS(NLON*NLAT)
      REAL(KIND=jprb) AFULL(NLEV), BFULL(NLEV)
C
C-----------------------------------------------------------------
c
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
c
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
c
      real(kind=jprb) estab,destab,estab_water
c
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),
     x              estab_water(nstart:nstop)
c
c--------------------------------------------------------------------
c
      real(kind=jprb) esat,esat_water,desdt,tt
c
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
C
C-----------------------------------------------------------------
C
C     LOCAL VARIABLES
C
      INTEGER(KIND=jpim) KHOR,NHOR,KLEV
      REAL(KIND=jprb) EPSILO,ZEPSI,ZPP,ZES
C
C-----------------------------------------------------------------
C
      NHOR  = NLON*NLAT
      EPSILO = 0.622_jprb
      ZEPSI = EPSILO
C
      DO  KLEV=TOPLEV,NLEV
         DO  KHOR=1,NHOR
C
            ZPP = AFULL(KLEV) + PS(KHOR)*BFULL(KLEV)
            ZES = ESAT_WATER( T(KHOR,KLEV) )
C
            RH(KHOR,KLEV) = ZPP*Q(KHOR,KLEV)/(ZEPSI*ZES)
C
            IF( RH(KHOR,KLEV) .LT. 0._jprb ) RH(KHOR,KLEV) = 0._jprb
C
         end do
c
      end do
c
C-------------------------------------------------------------------
C
      RETURN
      END
