      subroutine ncop(filename,loverw,ncid)
      use netcdf
      IMPLICIT NONE
      character(len=*), INTENT(IN)  ::filename
      logical, INTENT(IN) :: loverw
      integer, INTENT(OUT) :: ncid
      character(len=nf90_max_name)  :: fname
      INTEGER :: ICODR
!
      fname = filename(1:len_trim(filename))

      if (loverw) then
! ouverture en ecriture
        icodr=nf90_open(fname,nf90_write,ncid)
      else
! ouverture en lecture seulement
        icodr=nf90_open(fname,nf90_nowrite,ncid)
      endif
      if (icodr/=nf90_noerr) then
       print *,' ncop: erreur ouverture fichier '                       &
              ,filename(1:len_trim(filename)),'->',nf90_strerror(icodr)
       stop       
      else
       print *,' ncop:ouverture fichier ',filename(1:len_trim(filename))
      endif
      return
      endsubroutine ncop
