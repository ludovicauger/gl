SUBROUTINE lightning_lfa(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate lightning intensity based on vertically integrated ice
 ! (cloud ice, snow and graupel) and graupel flux at the level where
 ! temperature is -15 C.
 !
 ! Esbjörn Olsson SMHI, 2015
 ! 

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key,maxkey

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: ppp,ix,jy,kz,lev

 REAL(KIND=jprb)    :: gr(geo%nlon,geo%nlat,geo%nlev),       &
                       vinti(geo%nlon,geo%nlat),             &
                       vints(geo%nlon,geo%nlat),             &
                       vintg(geo%nlon,geo%nlat),             &
                       vinttot(geo%nlon,geo%nlat),           &
                       t(geo%nlon,geo%nlat,geo%nlev),        &
                       w(geo%nlon,geo%nlat,geo%nlev),        &
                       lfa(geo%nlon,geo%nlat),               &
                       lgfx(geo%nlon,geo%nlat),              &
                       lvii(geo%nlon,geo%nlat)

 REAL(KIND=jprb) :: f1,f2,w1,w2,tgfx

 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 !

 write(*,*)'in to lightning_lfa type, ppp= ',readkey(par_ind)%ppp

 vinti(:,:) = 0._jprb
 vints(:,:) = 0._jprb
 vintg(:,:) = 0._jprb
 vinttot(:,:) = 0._jprb
 lfa(:,:) = 0._jprb

 f1 = 0.042_jprb
 f2 = 0.2_jprb
 w1 = 0.5_jprb
 w2 = 1._jprb-w1
 tgfx = 258.15_jprb

 key%ggg=253

 key%ttt = 109
 key%tri = 000

 DO kz = 1,geo%nlev

    key%lll = kz
    key%ppp = 040
    
    CALL soft_check_key(key,readkey,nreadkey)
    w(:,:,kz)= allfld(:,:,key%pos)

    key%ppp = 011
    
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,kz)= allfld(:,:,key%pos)

    key%ppp = 201
    
    CALL soft_check_key(key,readkey,nreadkey)
    gr(:,:,kz)= MAX(allfld(:,:,key%pos),0._jprb)

 ENDDO

 ! 
 ! get vertical column values (kg/m2) for all solid hydrometeors
 !

 ppp = 58
 CALL get_column_integral(ppp,nreadkey,readkey,geo,allfld,vinti)
 ppp = 184
 CALL get_column_integral(ppp,nreadkey,readkey,geo,allfld,vints)
 ppp = 201
 CALL get_column_integral(ppp,nreadkey,readkey,geo,allfld,vintg)
 
 vinttot = vinti + vints + vintg

 DO jy = 1,geo%nlat

    DO ix = 1,geo%nlon

       lvii(ix,jy) = f2*vinttot(ix,jy)

       lev = geo%nlev - 5               ! To exclude ground inversions

       DO WHILE(t(ix,jy,lev) > tgfx)

          lev = lev - 1

       ENDDO
       if(w(ix,jy,lev) > 1._jprb)WRITE(*,*)ix,jy,lev,w(ix,jy,lev),gr(ix,jy,lev)*1000._jprb

       lgfx(ix,jy) = f1*w(ix,jy,lev)*gr(ix,jy,lev)*1000._jprb

       lfa(ix,jy) = w1*lgfx(ix,jy) + w2*lvii(ix,jy)

    ENDDO

 ENDDO

 WRITE(*,*)'Max gfx: ',MAXVAL(lgfx)
 WRITE(*,*)'Max vii: ',MAXVAL(lvii)
 WRITE(*,*)'Max gr: ',MAXVAL(gr)
 WRITE(*,*)'Max w: ',MAXVAL(w)

 if(readkey(par_ind)%ppp == 208)then
    
    allfld(:,:,par_ind) = 12._jprb*lfa(:,:)
!    allfld(:,:,par_ind) = 12._jprb*lvii(:,:)
!    allfld(:,:,par_ind) = 12._jprb*lgfx(:,:)

 endif

 RETURN

END SUBROUTINE lightning_lfa
