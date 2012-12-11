      subroutine buget_opera_pixel(ktdexl,ktdexp,&
     &      cnames,cunits,&
     &      anel,&
     &      kel,values,ktdexl_img,&
     &      ktdexp_img,cnames_img,cunits_img,kvals_img,values_img,&
     &      ksize_img_bytes,ipixels,kpixel_size,&
     &      verbosity)
!
!**** *buget_opera_image*
!
!
!     purpose.
!     --------
!          apply delayed repetitions to get full image
!
!
!**   interface.
!     ----------
!
!          *call* *buget_opera_image(ksec1,ktdexl,ktdexp,cnames,cunits,
!                  kel,values,cvals,
!                  ktdexl_img,ktdexp_img,cnames_img,cunits_img,
!                  kvals_img,values_img,cvals_img,image,kpixel_size,kerr)
!
!        input :
!               *ksec1*      -  an integer array of at least 40 words containing bufr section 1
!               *ktdexl*     -  an integer variable containing number of expanded data descriptors
!               *ktdexp*     -  an integer array containing the list of ktdexl data descriptors
!               *cnames*     -  a character*64  array of jelem containing element names
!               *cunits*     -  a character*24 array of jelem containig bufr table b units
!               *jelem*      -  an integer containing expected number of expanded elements
!               *kel*      -  an integer containing expected number of data elelemnts
!               *values*     -  a real array containing expanded values
!               *cvals*      -  a character*80 array containing character values
!        output:
!               *ktdexl_img* - an integer variable containing number of expanded data descriptors
!               *ktdexp_img* - an integer array containing the list of ktdexl_img data descriptors
!               *cnames_img* - a character*64  array of jelem containing element names
!               *cunits_img* - a character*24 array of jelem containig bufr table b units
!               *kvals_img*  - an integer containing  number pixels in image
!               *values_img* - a real array containing expanded values
!               *cvals_img*  - a character*80 array containing character values
!               *pixels*     - integer array containing pixel values
!               *kpixel_size*- integer containing pixel size in bytes
!               *kerr*    -  returned error code
!
!     Method.
!     -------
!
!           none.
!
!
!     Externals.
!     ----------
!
!
!     Reference.
!     ----------
!
!          none.
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       02/04/2008
!
!
!     Modifications.
!     --------------
!
!          none.
!
!
      implicit none
!
!
#     include "parameter.h"
!
      integer, parameter :: jpixel=10000000
!
      integer*4 image(jpixel)
      integer*4 ipixels(*)
!     
      integer   ktdexp(*)
      integer   ktdexp_img(*)
      integer   irow
      integer   iimg
      integer   iobs
      integer   image_start
      integer   ktdexl
      integer   ktdexl_img
      integer   kvals_img
      integer   ksize_img_bytes
      integer   i_n_byte
      integer   kpixel_size
      integer   minpix
      integer   maxpix
      integer   i,j,n,imx
      integer   i_repeat
      integer   ierr
      integer   ival
      integer   nbpt
      integer   nbpw
      integer   nwpt
      integer   iret
      integer   slcnt
      real*8    anel(*)
      real*8    values_img(*)
!
      character(len=64) cnames(*),cnames_img(*)
      character(len=24) cunits(*),cunits_img(*)
!
      integer kel
      integer,intent(in) :: verbosity
      real*8 :: values(jwork)
      real*8, parameter :: rmiss=1.7e38
      real*8, parameter :: eps=10.d-8
!
!     ------------------------------------------------------------------
!
      irow=0
      do i=1,ktdexl
      if(ktdexp(i).eq.005031) then
         irow=irow+1
      end if
      end do

      iimg=0
      do i=1,ktdexl
      if(ktdexp(i).eq.002135) then
         iimg=iimg+1
      end if
      end do

!
      i_n_byte=0
      do i=1,ktdexl
!ew        write(6,1001)i,':', ktdexp(i),cnames(i),values(i),cunits(i)
!ew 1001 format(i,x,a,x,i,x,a,x,f,x,a)
      if(ktdexp(i).eq.030001) then
         i_n_byte=1
      elseif(ktdexp(i).eq.030002) then
         i_n_byte=1
      elseif(ktdexp(i).eq.030004) then
         i_n_byte=2 
      end if
      end do


      print*,'size of pixel in bytes=',i_n_byte
      print*,'total number of images=',iimg
      print*,'number rows per image =',irow/iimg

      do i=2,ktdexl
       if(ktdexp(i).eq.005031.and.ktdexp(i-1).eq.031002) then
         image_start=i-1
         go to 100
       end if
      end do
!
 100  continue
!
      do i=1,image_start-1
        ktdexp_img(i)=ktdexp(i)
      end do

      ktdexl_img=image_start-1
!
      if ( verbosity > 0 ) print*,'ktdexl_img=',ktdexl_img
      if ( verbosity > 0 ) print*,'image_start=',image_start
!
      do i=1,image_start-1
        values_img(i)=values(i)
        cnames_img(i)=cnames(i)
        cunits_img(i)=cunits(i)
      end do
!
!      do i=1,ktdexl
!        write(6,'(i6,i6,1x,a64,e23.14e3,1x,a24)') i,ktdexp(i),cnames(i), values(i),cunits(i)
!      end do
!
      nbpw=jbpw
      nwpt=1
      nbpt=0
      imx=0
      minpix=256
      maxpix=0
      slcnt=0
      do i=image_start-1,ktdexl
!      if(ktdexp(i).eq.005031) then
!        if ( verbosity > 9 ) then
!          write(6,*)myname, ': found 005031'
!        endif
!      end if
      if(ktdexp(i).eq.002135) then
            slcnt=slcnt+1
            anel(slcnt)=values(i)
            if ( verbosity > 0 ) print*,'anel=',slcnt, anel(slcnt)
      elseif(ktdexp(i).eq.030001.and.ktdexp(i-1).eq.031012) then
            i_repeat=nint(values(i-1))
            do j=1,i_repeat
            imx=imx+1
            if(abs(values(i)-rmiss)/rmiss.lt.eps) then
               ipixels(imx)=255
            else
               if(nint(values(i)).lt.minpix) minpix=nint(values(i))
               if(nint(values(i)).gt.maxpix) maxpix=nint(values(i))
               ival=nint(values(i))
               ipixels(imx)=ival
            end if
            end do
      elseif(ktdexp(i).eq.030002.and.ktdexp(i-1).eq.031012) then
            i_repeat=nint(values(i-1))
            do j=1,i_repeat
            imx=imx+1
            if(abs(values(i)-rmiss)/rmiss.lt.eps) then
               ipixels(imx)=255
               call bupck(nbpw,image(nwpt),255,nwpt,nbpt,8,ierr)
            else
               if(nint(values(i)).lt.minpix) minpix=nint(values(i))
               if(nint(values(i)).gt.maxpix) maxpix=nint(values(i))
               ival=nint(values(i))
               ipixels(imx)=ival
            end if
            end do
      elseif(ktdexp(i).eq.030004.and.ktdexp(i-1).eq.031012) then
            i_repeat=nint(values(i-1))
            do j=1,i_repeat
            imx=imx+1
            if(abs(values(i)-rmiss)/rmiss.lt.eps) then
               ipixels(imx)=65535
            else
               if(nint(values(i)).lt.minpix) minpix=nint(values(i))
               if(nint(values(i)).gt.maxpix) maxpix=nint(values(i))
               ival=nint(values(i))
               ipixels(imx)=ival
            end if
            end do
      elseif(ktdexp(i).eq.030001.and.ktdexp(i-1).eq.031011) then
            i_repeat=nint(values(i-1))
            do j=1,i_repeat
            imx=imx+1
            if(abs(values(i)-rmiss)/rmiss.lt.eps) then
               ipixels(imx)=255
            else
               if(nint(values(i)).lt.minpix) minpix=nint(values(i))
               if(nint(values(i)).gt.maxpix) maxpix=nint(values(i))
               ival=nint(values(i))
               ipixels(imx)=ival
            end if
            end do
      elseif(ktdexp(i).eq.030002.and.ktdexp(i-1).eq.031011) then
            i_repeat=nint(values(i-1))
            do j=1,i_repeat
            imx=imx+1
            if(abs(values(i)-rmiss)/rmiss.lt.eps) then
               ipixels(imx)=255
            else
               if(nint(values(i)).lt.minpix) minpix=nint(values(i))
               if(nint(values(i)).gt.maxpix) maxpix=nint(values(i))
               ival=nint(values(i))
               ipixels(imx)=ival
            end if
            end do
      elseif(ktdexp(i).eq.030004.and.ktdexp(i-1).eq.031011) then
            i_repeat=nint(values(i-1))
            do j=1,i_repeat
            imx=imx+1
            if(abs(values(i)-rmiss)/rmiss.lt.eps) then
               ipixels(imx)=65535
            else
               if(nint(values(i)).lt.minpix) minpix=nint(values(i))
               if(nint(values(i)).gt.maxpix) maxpix=nint(values(i))
               ival=nint(values(i))
               ipixels(imx)=ival
            end if
            end do
      elseif(ktdexp(i).eq.030001) then
            imx=imx+1
            if(abs(values(i)-rmiss)/rmiss.lt.eps) then
               ipixels(imx)=255
            else 
               if(nint(values(i)).lt.minpix) minpix=nint(values(i))
               if(nint(values(i)).gt.maxpix) maxpix=nint(values(i))
               ival=nint(values(i))
               ipixels(imx)=ival
            end if
      elseif(ktdexp(i).eq.030002) then
            imx=imx+1
            if(abs(values(i)-rmiss)/rmiss.lt.eps) then
               ipixels(imx)=255
            else
               if(nint(values(i)).lt.minpix) minpix=nint(values(i))
               if(nint(values(i)).gt.maxpix) maxpix=nint(values(i))
               ival=nint(values(i))
               ipixels(imx)=ival
            end if
      elseif(ktdexp(i).eq.030004) then
            imx=imx+1
            if(abs(values(i)-rmiss)/rmiss.lt.eps) then
               ipixels(imx)=65355
            else
               if(nint(values(i)).lt.minpix) minpix=nint(values(i))
               if(nint(values(i)).gt.maxpix) maxpix=nint(values(i))
               ival=nint(values(i))
               ipixels(imx)=ival
            end if
      end if
      end do
!
      ksize_img_bytes=imx*i_n_byte
      kpixel_size=i_n_byte
      kvals_img=imx
      print*,'minpix pixel value=',minpix
      print*,'maxpix pixel value=',maxpix
      print*,'number of pixels read=',kvals_img
!      print*,'image size bytes=',ksize_img_bytes
!
      go to 900
!
      write(*,'(1h ,a)') 'open error on input file'
      go to 900
!
      if(iret.eq.-1) then
         print*,'number of records processed ',n
         print*,'number of observations      ',iobs
      else
         print*,' bufr : error= ',ierr
      end if
!
 900  continue
!
!
!     ------------------------------------------------------------------
      return
      end subroutine buget_opera_pixel
