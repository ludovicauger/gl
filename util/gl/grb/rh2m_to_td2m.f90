SUBROUTINE prep_rh2m_to_td2m(par_ind,nreadkey,readkey,geo,allfld)

 !
 ! Interface to rh2m_to_td2m
 !

 USE glkind,   ONLY : jpim,jprb
 USE typez,    ONLY : geometry,gribkey
 USE griblist, ONLY : soft_check_key

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 REAL(KIND=jprb), POINTER :: ps(:,:),t2m(:,:),rh2m(:,:),td2m(:,:)
 TYPE(gribkey) :: key


 !----------------------------------------

 key%ttt = 105
 key%lll = 0
 key%tri = 000

 key%ppp = 001
 CALL soft_check_key(key,readkey,nreadkey)
 ps => allfld(:,:,key%pos)

 key%lll = 2
 key%ppp = 011
 CALL soft_check_key(key,readkey,nreadkey)
 t2m => allfld(:,:,key%pos)

 key%ppp = 052
 CALL soft_check_key(key,readkey,nreadkey)
 rh2m => allfld(:,:,key%pos)

 td2m => allfld(:,:,par_ind)

 CALL rh2m_to_td2m(geo%nlon,geo%nlat,ps,t2m,rh2m,td2m)

 NULLIFY(ps,t2m,rh2m,td2m)

 RETURN
END SUBROUTINE
SUBROUTINE rh2m_to_td2m(nlon,nlat,ps,t2m,rh2m,td2m)
!
!     Derive dew point temperature from ps and q using HIRLAM
!     formulae
!
!     Xiaohua Yang, 2008
!
      use glkind, only: jpim,jprb
      implicit none

      integer(kind=jpim), intent(in) :: nlon,nlat
      real(kind=jprb), intent(in) ::  &
     &        ps(nlon,nlat),          &
     &        t2m(nlon,nlat),         &
     &       rh2m(nlon,nlat)
      real(kind=jprb), intent(out) :: &
     &        td2m(nlon,nlat)
!
      integer(kind=jpim) :: i,j
      real(kind=jprb) tdpre,q2m
!
!-------------------------------------------------------------------------------
!
!     Look-up tables for water vapour satuartion pressure
!
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
!
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
!
      real(kind=jprb) estab,estab_water,destab
!
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),           &
     &              estab_water(nstart:nstop)
!
      real(kind=jprb) esat,desdt,tt,esat_water
!
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))

!----------------------------------------------------------------------
!
!*  SATURATION WATER VAPOUR LOOK-UP-TABLE
!
!   FUNCTION TO COMPUTE DEW POINT TEMPERATURE (BOLTON'S FORMULA)
!
!  !! WARNING: EVERYTHING IN MKS UNITS !!
!
      real(kind=jprb) t2es, q2e,targ, ptarg, qtarg, earg, es2t
      T2ES(TARG)=100._jprb*(6.112_jprb*                                 &
     &                EXP(17.67_jprb*(TARG-273.16_jprb)/                &
     &                ((TARG-273.16_jprb)+243.5_jprb)))

      Q2E(PTARG,QTARG)=PTARG*QTARG/(0.622_jprb+                         &
     &                       QTARG*(1._jprb-0.622_jprb))

      ES2T(EARG)=273.16_jprb+243.5_jprb*                                &
     &   LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb)              &
     &   /(17.67_jprb-LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb))

!
!-------------------------------------------------------------------------------
!
!     Initialization of saturation pressure tables
!
      call tabdef

!
! convert rh to q
!
      do j=1,nlat
       do i=1,nlon
         q2m = 0.622_jprb*rh2m(i,j)*esat(t2m(i,j))/                &
     &   (ps(i,j) - 0.378_jprb*rh2m(i,j)*esat(t2m(i,j)))
         TD2m(i,j)=ES2T(Q2E(ps(i,j),q2m))
       enddo
      enddo

END SUBROUTINE rh2m_to_td2m
