      subroutine sal_common(nx,ny,maxobj,pmod,pobs,                     &
     &                      year,month,day,accu,                        &
     &                      mdv,delta,                                  &
     &                      thresh_scale,rvalue)

!-----------------------------------------------------------------------
!     computation of the noval precipitation error measure SAL:
!     concept: H.Wernli, co-workers: M.Paulat and C.Frei
!
!     author: M.Paulat          Version: 1.0 (July 2007)
!     date: December 2005 / Modifications: 2006, 2007
!-----------------------------------------------------------------------

      use glkind, only: jpim,jprb
      implicit none

!!!   input
      integer(kind=jpim),   intent(in) :: nx,ny
      real(kind=jprb),      intent(in) :: pmod(nx,ny),pobs(nx,ny),      &
     &                         mdv,delta,                               &
     &                         thresh_scale,rvalue
      character, intent(in) :: year*4,month*2,day*2,accu*2

!!!   data-variables
      integer(kind=jpim) i,j

!!!   miscs
      integer(kind=jpim)   A,B,C,D
      integer(kind=jpim) cmod,cobs

!!!   calculated in amplitude_prog
      real(kind=jprb) summod,sumobs
      real(kind=jprb) threshmod,threshobs

!!!   calculated in location_prog
      real(kind=jprb) cgxmod,cgymod,cgxobs,cgyobs
      real(kind=jprb) distance,dist

!!!   calculated in subroutine 'objects'
      integer(kind=jpim) nobjmod,nobjobs,maxobj,maxgp
      integer(kind=jpim) iobj(maxobj,nx*ny),jobj(maxobj,nx*ny),         &
     &                   sobj(maxobj)
!!!   ------------->(nobj,sobj)------->(nobj,sobj)------->(nobj)

!!!   calculated in structure_prog
      real(kind=jprb) volmod,volobs

!!!   calculated in location_prog2
      real(kind=jprb) dmomod,dmoobs,sumrrmod,sumrrobs

!!!   SAL-variables
      real(kind=jprb) amp,loc,struc,obj_amp

!-------------------------------------------------------------------
      if (nx .eq. 1 .or. ny .eq. 1) then
         stop '*** dimension for nx and/or ny not defined'
      endif
      maxgp=nx*ny
!-------------------------------------------------------------------
!===================================================================
!cc   Input data for SAL
!     call read_data(nx,ny,year,month,day,accu,pmod,pobs,mdv)
!     nx         number of gridpoints in x-direction (longitude)
!     ny         number of gridpoints in y-direction (latitude)
!     year       data taken from which year (e.g. year='2007')
!     month      data taken from which month (e.g. month='03' for March)
!     day        data taken from which day (e.g. day='22')
!     accu       time resolution of the datasest (daily sums: accu=24)
!     pmod       precipitation field model (dimension(nx,ny))
!     pobs       precipitation field observations (dimension(nx,ny))
!     mdv        missing data value within the precipitation field
!     delta      gridpoint distance: here delta(x)=delta(y)
!=====================================================================

!-------------------------------------------------------------------
!!!   initialize the contingency table
      A=0
      B=0
      C=0
      D=0

!-------------------------------------------------------------------
!cc   calculate the number of gridpoints that are not equal to
!cc   missing data value (mdv)
      cmod=0
      cobs=0
      do i=1,nx
         do j=1,ny
            if (pmod(i,j) .ne. mdv) then
               cmod=cmod+1
            endif
            if (pobs(i,j) .ne. mdv) then
               cobs=cobs+1
            endif
         enddo
      enddo

!-------------------------------------------------------------------
!     SAL: A-component
!===================================================================
      call amplitude_common(nx,ny,pmod,pobs,cmod,cobs,amp,summod,       &
     &     sumobs,threshmod,threshobs,thresh_scale,rvalue,A,B,C,D)
!     threshmod     input threshold value for definition of objects
!     (model)
!     threshobs     input threshold value for definition of objects
!     (observations)
!     amp           amplitude error
!     summod        precipitation sum in the model field
!     sumobs        precipitation sum in the observational field
!===================================================================

!-------------------------------------------------------------------
!     SAL: L-component part I: CG(AREA)
!cc   calculation of the center of gravity within the precipitation
!cc   fields (models and observations)
!===================================================================
      call location_common(nx,ny,pmod,pobs,delta,summod,sumobs,dist,    &
     &     cgxmod,cgymod,cgxobs,cgyobs,distance,mdv)
!     dist          distance [in km] between the two center of gravities
!     cg....        center of gravity coordinate (xmod,ymod;xobs,yobs)
!     distance      maximum possible distance within the chosen area
!     in km ----> will be calculated in location_prog !!!
!===================================================================

!-------------------------------------------------------------------
!     SAL: S-component and L-component part II (moment of inertia)

!     nobj(mod,obs) output number of objects found
!     sobj          output 1d-array with number of gp for each object
!     iobj          output 2d-array with i-index values for every object gp
!     jobj          output 2d-array with j-index values for every object gp
!===================================================================
!     structure computation for model-file
      if (summod .gt. 0._jprb) then
!!!   searching the objects in a precipitation-field (model)
         call objects_common(pmod,nx,ny,threshmod,mdv,nobjmod,sobj,     &
     &        iobj,jobj,maxobj,maxgp)
      elseif (summod .lt. 0._jprb) then
         nobjmod=-99
      else
         nobjmod=0
      endif

      if (nobjmod .gt. 0) then
         call structure_common(nx,ny,pmod,nobjmod,sobj,iobj,jobj,volmod,&
     &        threshmod,maxobj,maxgp)
!     volmod   averaged volume of all (scaled) object volumes
         call location2_common(nx,ny,pmod,delta,nobjmod,sobj,iobj,jobj, &
     &        cgxmod,cgymod,maxobj,maxgp,dmomod,sumrrmod)
         dmomod=dmomod/distance
!     dmomod  distance of the moment of inertia to the center of gravity
!     [in km]
      elseif (nobjmod .lt. 0) then
         volmod=-999._jprb
         dmomod=0._jprb
      else
         volmod=0._jprb
         dmomod=0._jprb
      endif

!     structure computation for obs-file
      if (sumobs .gt. 0._jprb) then
         call objects_common(pobs,nx,ny,threshobs,mdv,nobjobs,sobj,     &
     &        iobj,jobj,maxobj,maxgp)
      elseif (sumobs .lt. 0._jprb) then
         nobjobs=-99
      else
         nobjobs=0
      endif
      if (nobjobs .gt. 0) then
         call structure_common(nx,ny,pobs,nobjobs,sobj,iobj,jobj,volobs,&
     &        threshobs,maxobj,maxgp)
         call location2_common(nx,ny,pobs,delta,nobjobs,sobj,iobj,jobj, &
     &        cgxobs,cgyobs,maxobj,maxgp,dmoobs,sumrrobs)
         dmoobs=dmoobs/distance
      elseif (nobjobs .lt. 0) then
         volobs=-999._jprb
         dmoobs=0._jprb
      else
         volobs=0._jprb
         dmoobs=0._jprb
      endif

      if (volmod .gt. 0._jprb .and. volobs .gt. 0._jprb) then
         struc=(volmod-volobs)/(0.5_jprb*(volmod+volobs))
      elseif (volmod .eq. 0._jprb .and. volobs .eq. 0._jprb) then
         struc=0._jprb
      else
         struc=-9.999_jprb
      endif
!     struc    structure error

!-------------------------------------------------------------------
!     L-component (part I + 2 * part II)
      if (dist .ne. -9.999_jprb) then
         loc=dist+2*abs(dmomod-dmoobs)
      else
         loc=-9.999_jprb
      endif
!     loc     location error
!-------------------------------------------------------------------

!===================================================================
!cc   OUTPUT - FILE
!===================================================================

!     Calculate amplitude error for identified objects.
!     May differ from domain amplitude error

      obj_amp = (sumrrmod - sumrrobs)/(0.5_jprb*(sumrrmod+sumrrobs))

      open(21,file='scatter_plot.dat',status='unknown',                 &
     & position='append')
      write(21,'(A4,3A2,4f6.2)')year,month,day,accu,struc,              &
     & amp,loc,obj_amp

      open(20,file='sal_output.dat',position='append')

      write(20,*) '++++++++ verified model:       ++++++++++++'
      write(20,'(3a)') '   prec.sums: ',accu,' h'
      write(20,*) '+++++++++++++++++++++++++++++++++++++++++++'
      write(20,*) '+++++++++++++++++++++++++++++++++++++++++++'
      write(20,'(a)') '      A      B      C      D'
      write(20,*) '-------------------------------------------'
      write(20,'(4(2x,i5))') A,B,C,D
      write(20,*) '+++++++++++++++++++++++++++++++++++++++++++'
      write(20,*) ' '
      write(20,'(4a)') ' date   hour  ',                                &
     &     'coMO(x|y)     coOB(x|y)    sumMO[mm]  sumOB[mm]',           &
     &     '   thrMO[mm]  thrOB[mm]   #oMO  #oOB   vol/oMO',            &
     &     '    vol/oOB      S       A       L'
      write(20,'(4a)') '============================',                  &
     &     '============================================',              &
     &     '=========================================',                 &
     &     '============================='

      write(20,666) year,month,day,accu,cgxmod,cgymod,cgxobs,cgyobs,    &
     &     summod,sumobs,threshmod,threshobs,nobjmod,nobjobs,           &
     &     volmod,volobs,struc,amp,loc

      close(20)

 666  format(a,a,a,1x,a,1x,2(1x,f5.1),2x,2(1x,f5.1),2x,f10.2,1x,f10.2,  &
     &     5x,f6.3,5x,f6.3,4x,i3,3x,i3,2x,f9.2,2x,f9.2,3x,              &
     &     f6.3,2x,f6.3,2x,f6.3)
!===================================================================

      end subroutine sal_common
