SUBROUTINE AITOSU  & 
  (knchpf, knpf, klev, kprof, novlp, pclfr, pcldemis, pait, pais)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

!
! Description:
! To compute the weights of the black-body-derived radiances
!
!
! Method:
!     Washinsgton and Williamson, 1977, Methods in Computational Physics, 111-172.
!     Geleyn and Hollingsworth, 1979, Beitr. Phys. Atmosph., 52, 1-16.
!     Raisanen, 1998, Mon. Wea. Rev., 126, 3336-3340.
!
! NB: No distinction is made between upward and downward cloud emissivity. 
!
! History:
! Version   Date        Comment
! -------   ----        -------
! 1         03/2000     Original code (F. Chevallier)
! 2         03/2001     Fortran 90    (F. Chevallier)
!

 IMPLICIT NONE

!
! Subroutine arguments
!
 INTEGER(KIND=JPIM), INTENT(in) :: knchpf         ! number of output radiances
 INTEGER(KIND=JPIM), INTENT(in) :: knpf           ! number of profiles
 INTEGER(KIND=JPIM), INTENT(in) :: klev           ! number of vertical levels
 INTEGER(KIND=JPIM), INTENT(in) :: novlp          ! overlap scheme
                                       ! 1 => Geleyn and Hollingsworth (1979)
                                       ! 2 => Raisanen (1998)
 INTEGER(KIND=JPIM), INTENT(in), DIMENSION(knchpf)   :: kprof   ! profile indices
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knpf,klev)   :: pclfr   ! cloud cover profile
 REAL(KIND=JPRB), INTENT(in), DIMENSION(knchpf,klev) :: pcldemis ! cloud emissivity
!
 REAL(KIND=JPRB), INTENT(out), DIMENSION(knchpf,klev+1) :: pait  ! weights at the toa
 REAL(KIND=JPRB), INTENT(out), DIMENSION(knchpf,klev+1) :: pais  ! weights at the surface
                                     ! klev+1 == clear-sky
!
! Local parameters:
!
 REAL(KIND=JPRB)   , PARAMETER :: repclc = 1.e-12
!
! Local scalars:
!
 INTEGER(KIND=JPIM) :: jk, jk1, jl, idp
 REAL(KIND=JPRB)    :: zcadj, ztr1, ztr2
!
! Local arrays:
!
 REAL(KIND=JPRB), DIMENSION(knchpf)          :: zclear, zcloud, zcont, zsum
 REAL(KIND=JPRB), DIMENSION(knchpf,klev+1)   :: zclm
 REAL(KIND=JPRB), DIMENSION(knchpf,klev)     :: zcldfr, zcldem, zeffem

!----------------------------------------
!
! Initialisations
!

 pait(:,:) = 0.
 pais(:,:) = 0.
 DO jk=1,klev
   DO jl=1,knchpf
     idp = kprof(jl)
     zcldem(jl,jk)= MIN(MAX(pcldemis(jl,jk),repclc),1.-repclc)
     zcldfr(jl,jk)= MIN(MAX(pclfr(idp,jk),repclc),1.-repclc)
     zeffem(jl,jk)= pcldemis(jl,jk) * pclfr(idp,jk)
     zeffem(jl,jk)= MIN(MAX(zeffem(jl,jk),repclc),1.-repclc)
   END DO
 END DO

!----------------------------------------
!
! Effect of cloudiness on toa radiances
!

!
! Cloud cover matrix
!
! zclm(jk2) is the obscuration factor by cloud layers between
! half-levels jk1 and jk2 as seen from jk1
! jk1 is the top of the atmosphere (toa)
!

 zclm(:,:) = 0.
 zcloud(:) = 0.

 jk1 = 1 ! level of top of the atmosphere

 DO jl = 1,knchpf
   zclear(jl)= 1.
   zcloud(jl)= 0.
   zcont(jl) = zeffem(jl,jk1)
   zsum(jl)  = zcont(jl)
   zclm(jl,jk1+1) = zsum(jl)
 END DO

 IF (novlp == 1) THEN
!* maximum-random (Geleyn and Hollingsworth 1979)
   DO jk = jk1 , klev       ! layer loop
     DO jl = 1,knchpf
       zclear(jl) = zclear(jl)*(1.-MAX(zeffem(jl,jk),zcloud(jl))) &
                   /(1.-MIN(zcloud(jl),1.-repclc))
       zclm(jl,jk+1) = 1. - zclear(jl)
       zcloud(jl) = zeffem(jl,jk)
     END DO
   END DO
 ELSE IF (novlp == 2) THEN
!* maximum-random (Raisanen 1998)
   DO jk = jk1 + 1 , klev  ! layer loop
     DO jl = 1,knchpf
       ztr1 = zcont(jl)/zeffem(jl,jk-1)
       ztr2 = (1.-(zsum(jl)-zcont(jl))-ztr1*zcldfr(jl,jk-1)) &
             /(1.-zcldfr(jl,jk-1))
       zcadj = MIN(zcldfr(jl,jk),zcldfr(jl,jk-1))
       zcont(jl) = zcldem(jl,jk)*(zcadj*(1.-zcldem(jl,jk-1))*ztr1  &
                   +(zcldfr(jl,jk)-zcadj)*ztr2)
       zsum(jl) = zsum(jl) + zcont(jl)
       zclm(jl,jk+1) = zsum(jl)
     ENDDO
   ENDDO
 ENDIF

!
! Weight computation
!

! Contribution from clear-sky fraction

 DO jl = 1,knchpf
   pait(jl,klev+1) = 1. - zclm(jl,klev+1)
 ENDDO

! Contribution from cloudy layers

 DO jk = jk1, klev  ! layer loop
   DO jl = 1,knchpf
     pait(jl,jk) = zclm(jl,jk+1) - zclm(jl,jk)
   END DO
 END DO

!----------------------------------------
!
! Effect of cloudiness on surface radiances
!

!
! Cloud cover matrix
!
! zclm(jk) is now the obscuration factor by cloud layers between
! surface and jk as seen from the surface
!

 zclm(:,:) = 0.
 zcloud(:) = 0.

 DO jl = 1,knchpf
   zclear(jl)=1.
   zcloud(jl)=0.
   zcont(jl) = zeffem(jl,klev)
   zsum(jl) = zcont(jl)
   zclm(jl,klev) = zsum(jl)
 END DO

 IF (novlp == 1) THEN
!* maximum-random (Geleyn and Hollingsworth 1979)
   DO jk = klev, 1, -1       ! layer loop
     DO jl = 1,knchpf
       zclear(jl)=zclear(jl)*(1.-MAX(zeffem(jl,jk),zcloud(jl))) &
         /(1.-MIN(zcloud(jl),1.-repclc))
       zclm(jl,jk) = 1. - zclear(jl)
       zcloud(jl) = zeffem(jl,jk)
     END DO
   END DO
 ELSE IF (novlp == 2) THEN
!* maximum-random (Raisanen 1998)
   DO jk = klev - 1, 1, -1  ! layer loop
     DO jl = 1,knchpf
       ztr1 = zcont(jl)/zeffem(jl,jk+1)
       ztr2 = (1.-(zsum(jl)-zcont(jl))-ztr1*zcldfr(jl,jk+1)) &
         /(1.-zcldfr(jl,jk+1))
       zcadj = MIN(zcldfr(jl,jk),zcldfr(jl,jk+1))
       zcont(jl) = zcldem(jl,jk)*(zcadj*(1.-zcldem(jl,jk+1))*ztr1  &
         +(zcldfr(jl,jk)-zcadj)*ztr2)
       zsum(jl) = zsum(jl) + zcont(jl)
       zclm(jl,jk) = zsum(jl)
     END DO
   END DO
 END IF

!
! Weight computation
!

! Contribution from clear-sky fraction

 DO jl = 1,knchpf
   pais(jl,klev+1) = 1. - zclm(jl,1)
 ENDDO

! Contribution from cloudy layers

 DO jk = 1, klev  ! layer loop
   DO jl = 1,knchpf
     pais(jl,jk) = zclm(jl,jk) - zclm(jl,jk+1)
   ENDDO
 ENDDO

!-----------------------------------------------------------------------

 RETURN
 END SUBROUTINE AITOSU
