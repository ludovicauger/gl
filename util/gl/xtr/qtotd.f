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
      parameter (xndegr=100.,nstart=1316,nstop=37316)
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
 
      Q2E(PTARG,QTARG)=PTARG*QTARG/(0.622+QTARG*(1.-0.622))
 
      ES2T(EARG)=273.16+243.5*LOG((MAX(EARG,1.E-10_JPRB)/100.)/6.112)
     X           /(17.67-LOG((MAX(EARG,1.E-10_JPRB)/100.)/6.112))
 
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
      EPSILO = 0.622
      ZEPSI = EPSILO

      DO i=1,NHOR
      DO j=1,nlev
            TDPRE=afull(j)+bfull(j)*ps(i)
         IF(q(i,j).GT.1.e-16) THEN
           TD(i,j)=ES2T(Q2E(TDPRE,q(i,j)))
           IF(td(i,j).LT.0.) THEN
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
