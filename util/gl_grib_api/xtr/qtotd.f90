      SUBROUTINE QTOTD(Q,TD,PS,AFULL,BFULL,NLON,NLAT,NLEV)
!
      USE glkind, ONLY: jpim,jprb
      USE namelist_control , ONLY : rmisval
      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
      INTEGER(KIND=jpim) NLON,NLAT,NLEV
      REAL(KIND=jprb) Q(NLON*NLAT,NLEV),TD(NLON*NLAT,NLEV),             &
     &     PS(NLON*NLAT)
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
!*  SATURATION WATER VAPOUR LOOK-UP-TABLE
!
!   FUNCTION TO COMPUTE DEW POINT TEMPERATURE (BOLTON'S FORMULA)
!
!  !! WARNING: EVERYTHING IN MKS UNITS !!
!
      real(kind=jprb) q2e,ptarg, qtarg, earg, es2t

      Q2E(PTARG,QTARG)=                                                 &
     & PTARG*QTARG/(0.622_jprb+QTARG*(1._jprb-0.622_jprb))

      ES2T(EARG)=                                                       &
     & 273.16_jprb+243.5_jprb*                                          &
     & LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb)                &
     & /(17.67_jprb-LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb))

!
!
!-----------------------------------------------------------------
!
!     LOCAL VARIABLES
!
      INTEGER(KIND=jpim) NHOR,i,j
      REAL(KIND=jprb) EPSILO,ZEPSI,tdpre
!
!-----------------------------------------------------------------
!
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

!-------------------------------------------------------------------
!
      RETURN
      END SUBROUTINE QTOTD
