      SUBROUTINE QTOTD(Q,TD,T,PS,AFULL,BFULL,NLON,NLAT,NLEV)
C
      USE glkind, ONLY: jpim,jprb
      USE namelist_control , ONLY : rmisval
      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
      INTEGER(KIND=jpim) NLON,NLAT,NLEV
      REAL(KIND=jprb) Q(NLON*NLAT,NLEV),TD(NLON*NLAT,NLEV),
     X     T(NLON*NLAT,NLEV),PS(NLON*NLAT)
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
C
C*  SATURATION WATER VAPOUR LOOK-UP-TABLE
C
C   FUNCTION TO COMPUTE DEW POINT TEMPERATURE (BOLTON'S FORMULA)
C
C  !! WARNING: EVERYTHING IN MKS UNITS !!
C
      real(kind=jprb) q2e,targ, ptarg, qtarg, earg, es2t
 
      Q2E(PTARG,QTARG)=
     x PTARG*QTARG/(0.622_jprb+QTARG*(1._jprb-0.622_jprb))
 
      ES2T(EARG)=
     x 273.16_jprb+243.5_jprb*
     x LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb)
     x /(17.67_jprb-LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb))
 
c
C
C-----------------------------------------------------------------
C
C     LOCAL VARIABLES
C
      INTEGER(KIND=jpim) KHOR,NHOR,KLEV,i,j
      REAL(KIND=jprb) EPSILO,ZEPSI,ZPP,ZES,tdpre
C
C-----------------------------------------------------------------
C
      NHOR  = NLON*NLAT
      EPSILO = 0.622_jprb
      ZEPSI = EPSILO

      DO i=1,NHOR
      DO j=1,nlev
            TDPRE=afull(j)+bfull(j)*ps(i)
         IF(q(i,j) .GT. 1.e-16_jprb) THEN
           TD(i,j)=ES2T(Q2E(TDPRE,q(i,j)))
           IF(td(i,j) .LT. 0._jprb) THEN
              td(i,j)=rmisval
           ENDIF
         ELSE
           td(i,j)=rmisval
         ENDIF
      ENDDO
      ENDDO

C-------------------------------------------------------------------
C
      RETURN
      END
