program ice_netcdf
! --------------------------------------------------------------
! **** ** Lecture de fichier NETCDF et conversion en format ASCII Obsoul.
! --------------------------------------------------------------
! Sujet:
! Methode:
! Externes:
! Auteur:   2017-12, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
!
!-------------------------------------------------
! Déclarations.
!-------------------------------------------------
!
use netcdf
use mod_lececr_netcdf
use parkind1, only : jpim,jprb
implicit none
integer(kind=jpim) :: ncid ! nc id: unité logique du fichier NETCDF.
real(kind=jprb), dimension(:,:), pointer :: zlat
real(kind=jprb), dimension(:,:), pointer :: zlon
real(kind=jprb), dimension(:,:,:), pointer :: zdata
character(len=2000) :: clfs,cldate1,cldate2,clarticle,clfenh,clfesh
integer(kind=jpim) :: idate,ihh,ilat_varid,ilon_varid,istatus,iuls,ixc,iyc,jystereo,jxstereo
integer(kind=jpim) :: iaaaa,imm,iqq,iarg
real(kind=jprb) :: zval
!
!-------------------------------------------------
! Initialisation par défaut.
!-------------------------------------------------
!
!
!-------------------------------------------------
! Saisie de la ligne de commande.
!-------------------------------------------------
!
iarg=iargc() ! nombre d'arguments.
if(iarg /= 4) then
  !
  !-------------------------------------------------
  ! Le nombre d'arguments n'est pas celui requis
  ! pour exécuter. On fournit la documentation.
  !-------------------------------------------------
  !
  write(*,'(9a)') ' '
  write(*,'(9a)') 'OBJET: conversion de 2 fichiers NETCDF (Hémisphère Nord et Hémisphère Sud) en 1 fichier Obsoul.'
  write(*,'(9a)') ' '
  write(*,'(9a)') 'UTILISATION: netcdf2obsoul FICNH.nc FICSH.nc article FIC.obsoul'
  write(*,'(9a)') ' '
  write(*,'(9a)') 'EXEMPLE: '
  write(*,'(9a)') '  netcdf2obsoul ice_conc_nh_polstere-100_multi_201712031200.nc ice_conc_sh_polstere-100_multi_201712031200.nc ice_conc ice_conc.201712031200.obsoul'
  write(*,'(9a)') ' '
  stop
endif
!
!-------------------------------------------------
! Nombre d'arguments OK.
!-------------------------------------------------
!
call getarg(1,clfenh)
call getarg(2,clfesh)
call getarg(3,clarticle)
call getarg(4,clfs)
!
!-------------------------------------------------
! Ouverture.
!-------------------------------------------------
!
write(*,fmt=*) '------------------------------------------------------'
write(*,fmt=*) 'Ouverture de ',trim(clfenh)
istatus = nf90_open(clfenh, nf90_nowrite, ncid)
if (istatus /= nf90_noerr) call handle_err(istatus)
!
!-------------------------------------------------
! Date.
!-------------------------------------------------
!
istatus = nf90_get_att(ncid, nf90_global, "start_date", cldate1)
if (istatus /= nf90_noerr) call handle_err(istatus)
istatus = nf90_get_att(ncid, nf90_global, "stop_date", cldate2)
if (istatus /= nf90_noerr) call handle_err(istatus)
write(*,fmt=*) 'Date de début : ',trim(cldate1)
write(*,fmt=*) 'Date de fin   : ',trim(cldate1)
read(cldate1,fmt='(i4,1x,i2,1x,i2)') iaaaa,imm,iqq
idate=iaaaa*10000+imm*100+iqq
ihh=12
!
!-------------------------------------------------
! Lecture des données.
!-------------------------------------------------
!
call lecnetcdf(ncid,'lon',zlon)
call lecnetcdf(ncid,'lat',zlat)
call lecnetcdf(ncid,clarticle,zdata)

! Affichage des dimensions.
print *,'size (zlon) : ',size(zlon)
print *,'size (zlon,1) : ',size(zlon,1)
print *,'size (zlon,2) : ',size(zlon,2)
print *,'size (zlat) : ',size(zlat)
print *,'size (zdata) : ',size(zdata)

! Affichage des dimensions.
print *,'shape (zlon) : ',shape(zlon)
print *,'shape (zlat) : ',shape(zlat)
print *,'shape (zdata) : ',shape(zdata)
!
!-------------------------------------------------
! Fermeture.
!-------------------------------------------------
!
istatus = nf90_close(ncid)
if (istatus /= nf90_noerr) call handle_err(istatus)

ixc=size(zlon,1)
iyc=size(zlon,2)
!
!-------------------------------------------------
! Ecriture d'un fichier ASCII lon-lat-valeur.
!-------------------------------------------------
!
iuls=32 ; open(iuls,file=clfs,form='formatted')
write(iuls,fmt='(i8,2x,i2.2)') idate,ihh
do jxstereo=ixc,1,-1
  do jystereo=iyc,1,-1
    if(zdata(jxstereo,jystereo,1) > -900.) then
      if(trim(clarticle) == 'ice_conc') then
        !
        ! Conversion de 10000 èmes en %.
        !
        zval=zdata(jxstereo,jystereo,1)/10000.*100.
      else
        zval=zdata(jxstereo,jystereo,1)
      endif
      write(iuls,fmt='(f10.5,f11.5,f10.4)') zlon(jxstereo,jystereo),zlat(jxstereo,jystereo),zval
    endif
  enddo
enddo
deallocate(zlon)
deallocate(zlat)
deallocate(zdata)
!
!-------------------------------------------------
! Ouverture.
!-------------------------------------------------
!
write(*,fmt=*) '------------------------------------------------------'
write(*,fmt=*) 'Ouverture de ',trim(clfesh)
istatus = nf90_open(clfesh, nf90_nowrite, ncid)
if (istatus /= nf90_noerr) call handle_err(istatus)
!
!-------------------------------------------------
! Date.
!-------------------------------------------------
!
istatus = nf90_get_att(ncid, nf90_global, "start_date", cldate1)
if (istatus /= nf90_noerr) call handle_err(istatus)
istatus = nf90_get_att(ncid, nf90_global, "stop_date", cldate2)
if (istatus /= nf90_noerr) call handle_err(istatus)
write(*,fmt=*) 'Date de début : ',trim(cldate1)
write(*,fmt=*) 'Date de fin   : ',trim(cldate1)
read(cldate1,fmt='(i4,1x,i2,1x,i2)') iaaaa,imm,iqq
idate=iaaaa*10000+imm*100+iqq
ihh=12
!
!-------------------------------------------------
! Lecture des données.
!-------------------------------------------------
!
call lecnetcdf(ncid,'lon',zlon)
call lecnetcdf(ncid,'lat',zlat)
call lecnetcdf(ncid,clarticle,zdata)

! Affichage des dimensions.
print *,'size (zlon) : ',size(zlon)
print *,'size (zlon,1) : ',size(zlon,1)
print *,'size (zlon,2) : ',size(zlon,2)
print *,'size (zlat) : ',size(zlat)
print *,'size (zdata) : ',size(zdata)

! Affichage des dimensions.
print *,'shape (zlon) : ',shape(zlon)
print *,'shape (zlat) : ',shape(zlat)
print *,'shape (zdata) : ',shape(zdata)
!
!-------------------------------------------------
! Fermeture.
!-------------------------------------------------
!
istatus = nf90_close(ncid)
if (istatus /= nf90_noerr) call handle_err(istatus)

ixc=size(zlon,1)
iyc=size(zlon,2)
!
!-------------------------------------------------
! Ecriture d'un fichier ASCII lon-lat-valeur.
!-------------------------------------------------
!
do jxstereo=ixc,1,-1
  do jystereo=iyc,1,-1
    if(zdata(jxstereo,jystereo,1) > -900.) then
      if(trim(clarticle) == 'ice_conc') then
        !
        ! Conversion de 10000 èmes en %.
        !
        zval=zdata(jxstereo,jystereo,1)/10000.*100.
      else
        zval=zdata(jxstereo,jystereo,1)
      endif
      write(iuls,fmt='(f10.5,f11.5,f10.4)') zlon(jxstereo,jystereo),zlat(jxstereo,jystereo),zval
    endif
  enddo
enddo
deallocate(zlon)
deallocate(zlat)
deallocate(zdata)
!
!-------------------------------------------------
! Epilogue.
!-------------------------------------------------
!
close(iuls)
write(*,fmt=*) 'Fichier LLV écrit: ',trim(clfs)
end
