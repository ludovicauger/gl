      subroutine DragOtherFields(iter,k)
    
      use mod_kons, only : jprb 
      use mod_luio, only : nout
      use mod_flds, only : PRH,PTF5,PQF5,PCLWF5,PCIWF5,PSWF5,PRWF5,PGWF5
      use mod_radar, only : rdnam, idim, jdim, kmn
      use mod_fldalgn, only :  edata, gradx,grady,gradxy,lenf,digfilt, &
                               nfields2drag, cfield2drag, field2dragBounds
      use mod_mpi, only : myproc
      use mod_nml, only : verboselev

      implicit none

      integer, intent(in) :: iter, k
      integer :: ifld, ifld2d, kk
      real(kind=jprb) :: aux1,aux2,aux3
!     
!
      if ( iter == 1 ) then
      cfield2drag(1)='RH '
      cfield2drag(2)='T  '
      cfield2drag(3)='Q  '
      cfield2drag(4)='CLW'
      cfield2drag(5)='CIW'
      cfield2drag(6)='SW '
      cfield2drag(7)='RW '
      cfield2drag(8)='GW '
      endif

! For REF proxy is ifld=1
!
      ifld=1

      kk=k+kmn-1 

      do ifld2d=1,nfields2drag

      edata(:,:,ifld) = 0.0_jprb

      SELECT CASE (cfield2drag(ifld2d))

      CASE ( 'RH ')
      edata(1:idim,1:jdim,ifld) = PRH(:,:,kk)
      CASE ( 'T  ')
      edata(1:idim,1:jdim,ifld) = PTF5(:,:,kk)
      CASE ( 'Q  ')
      edata(1:idim,1:jdim,ifld) = PQF5(:,:,kk)
      CASE ( 'CLW')
      edata(1:idim,1:jdim,ifld) = PCLWF5(:,:,kk)
      CASE ( 'CIW')
      edata(1:idim,1:jdim,ifld) = PCIWF5(:,:,kk)
      CASE ( 'SW ')
      edata(1:idim,1:jdim,ifld) = PSWF5(:,:,kk)
      CASE ( 'RW ')
      edata(1:idim,1:jdim,ifld) = PRWF5(:,:,kk)
      CASE ( 'GW ')
      edata(1:idim,1:jdim,ifld) = PGWF5(:,:,kk)
      END SELECT

      if ( iter == 1 ) then
      field2dragBounds(ifld2d,k,1)=minval(edata(1:idim,1:jdim,ifld))
      field2dragBounds(ifld2d,k,2)=maxval(edata(1:idim,1:jdim,ifld))
      endif
 
      call differences_gsl (edata(:,:,ifld),gradx,grady,gradxy,2*idim,2*jdim,.TRUE.)

      edata(:,:,ifld+2)=0.0_jprb

      call DisplaceFLD(ifld,ifld2d,k,.TRUE.)

      SELECT CASE (cfield2drag(ifld2d))

      CASE ( 'RH ')
      PRH(:,:,kk) = edata(1:idim,1:jdim,ifld+2)
      CASE ( 'T  ')
      PTF5(:,:,kk) = edata(1:idim,1:jdim,ifld+2)
      CASE ( 'Q  ')
      PQF5(:,:,kk) = edata(1:idim,1:jdim,ifld+2)
      CASE ( 'CLW')
      PCLWF5(:,:,kk) = edata(1:idim,1:jdim,ifld+2)
      CASE ( 'CIW')
      PCIWF5(:,:,kk) = edata(1:idim,1:jdim,ifld+2)
      CASE ( 'SW ')
      PSWF5(:,:,kk) = edata(1:idim,1:jdim,ifld+2)
      CASE ( 'RW ')
      PRWF5(:,:,kk) = edata(1:idim,1:jdim,ifld+2)
      CASE ( 'GW ')
      PGWF5(:,:,kk) = edata(1:idim,1:jdim,ifld+2)
      END SELECT

      aux1=minval(edata(1:idim,1:jdim,ifld+2))
      aux2=maxval(edata(1:idim,1:jdim,ifld+2))
      aux3=sum(edata(1:idim,1:jdim,ifld+2))

      if ( verboselev == 2 ) write(nout(myproc),'(A,I2.2,A5,I2.2,X,I2.2,3(A5,E14.6))') &
      'DragOtherFields:'//trim(adjustl(rdnam))//' '//cfield2drag(ifld2d)//' iter ',iter,' lev=',k,kk,' min=',aux1,' max=',aux2,' sum=',aux3
      
      enddo

      end subroutine DragOtherFields 
