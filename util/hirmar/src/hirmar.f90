program hirmar

!     filters a hirlam GRIB file to a MARS acceptable GRIB file
!     optionally also creates a script that archives the fields in ECMWF MARS.

!     Per Kållberg, Ulf Andrae,  SMHI 2007

      implicit none

      !
      ! local types
      !

      type type_mars
         integer          ::  table,param,lev
      end type type_mars

      type type_lev

         integer                   :: levtype  = 0,              &
                                      levnum   = 0,              &
                                      step0    = 0,              &
                                      step     = 0,              &
                                      minlev   =  9999999,       &
                                      maxlev   = -9999999,       &
                                      date     = 0,              &
                                      time     = 0,              &
                                      lunout   = 0

         integer                   :: nrec = 0
         character(len=200)        :: outfile =''
         character(len=50 )        :: cstep =''
         type (type_mars), pointer :: d(:)

      end type type_lev

      integer, parameter :: lunarch  = 89
      integer, parameter :: max_skip = 100


      integer            :: minlev,maxlev,step,step0,first_lev
      integer, parameter :: maxlev_type = 100
      integer, parameter :: maxrec      = 1000
      type(type_lev)     :: table(maxlev_type)
      type(type_mars)    :: test_mars,skip_field(100)

      character(len=50)  :: cnum   = '',       &
                            cdum   = '',       &
                            clev   = '',       &
                            cdate  = '',       &
                            cstep  = '',       &
                            cstep0 = ''
      character(len=500) :: cpar   = ''


      integer jpgrib,jpfld,jpis1,jpis,jprs,jksf
      parameter (jpgrib=200000,jpfld=400000,jpis=1024,jprs=512,jksf=20)
   
      character*  2 mars_class,mars_type,mars_stream
      character*  4 mars_exp
      character* 32 mars_database
      character* 96 ut_dir,filin

      integer i,ii,ii_ind,j,outlen,record,nrec,iret,leng,lenp,luin,word,npts
      integer nmlev,marcla,martyp,marstr
      integer isec0(2),isec1(jpis),isec2(jpis),isec3(2),isec4(jpis)
      integer ksec0(2),ksec1(jpis),ksec2(jpis),ksec3(2),ksec4(jpis)
      integer ngrib,grib(jpgrib),kind(jksf),kpind,klind,kmind,ind1,ind2,ind3,k
      integer iarg

      logical print,create_archive_script,     &
              ab_loaded

      real psec2(jprs),rsec2(jprs),ssec2(jprs),psec3(2),rsec3(2),field(jpfld), &
           mmax,mean,mmin,alev(200),blev(200)


      ! External routines
 	
      external getarg
      integer, external :: iargc
      integer numarg
      

      namelist/namin/ut_dir,create_archive_script,          &
                     mars_database,mars_exp,mars_class,     &
                     mars_type,mars_stream,                 &
                     skip_field,                            &
                     print


      !
      ! Set namelist defaults
      !
      ut_dir                = '.'
      create_archive_script = .true.
      mars_database         = 'marsdev'
      mars_exp              = 'himar'
      mars_class            = 'se'
      mars_type             = 'fc'
      mars_stream           = 'da'
      skip_field            = type_mars(-1,-1,-1)
      print                 = .false.

      leng =jpgrib
      lenp =1

      record = 0
      !
      ! Read namelist
      !

      open(10,file='namin',status='old',iostat=iret)
      if ( iret == 0 ) then
         read  (10,namin)
         close (10)  
      endif
      write(6,namin)

      !
      ! Get inputfile
      !
      numarg = iargc()
      if ( numarg == 0 ) then
         write(6,*)'hirmar.x  file1 file2 ... fileN'
         stop
      endif

      !
      !     optionaly create a MARS Archive script that can be launched directly 
      !     after the execution of this program
      !


      iarg = 0

    3 continue
      iarg = iarg + 1 
      
      if ( iarg > numarg ) go to 2
      call getarg(iarg,filin)
      call pbopen(luin,filin,'r',iret)

      if(iret.ne.0)then
         write(6,'(2a)')filin(1:ind3-1),' could not be opened'
         write(6,'(a,i6)')'iret code=',iret
         call abort
      else
         write(6,'(2a)')' Opened file: ',trim(filin)
      endif

    1 continue

      record=record+1
      if(print)write(6,'(//,a,i3.3)')'next input record in is #',record
      call pbgrib(luin,grib,jpgrib*4,outlen,iret)

      if(iret.eq.-1)then
         if(print)write(6,'(a)')'no more input records. go to the finish.'
         call pbclose(luin,iret)
         write(6,*)' Closed ',trim(filin)
         go to 3
      else if(iret.ne.0)then
         write(6,'(a,i6,a,i3)')'pbgrib failed in record=',record,' error code=',iret
         write(6,'(a)')'call abort.'
         call abort
      endif

!     empty input GRIB sections before unpacking
      do j=1,jpis
         isec1(j)=0
         isec2(j)=0
         isec4(j)=0
      enddo
      do j=1,jprs
         psec2(j)=0.
      enddo

!     unpack
      call grsvck(0)
      lenp=jpfld
      leng=jpgrib
      call gribex(isec0,isec1,isec2,psec2,isec3,psec3,isec4,field,lenp,grib,leng,word,'D',iret)
      if(iret.gt.0)then
         write(6,'(a,i6,a,i3)')'gribex D failed in record=',record,' error code=',iret
         write(6,'(a)')'call abort'
         call abort
      endif

      if(isec1(06).eq.254 .or. .not. ab_loaded )then
!        this is the A&B record
         nmlev=isec2(12)/2
         if(print)then
            write(6,'(a,i4)')'this is the A&B record. number of model levels=nmlev=',nmlev
            write(6,'(a,i4)')'input isec0 for record',record
            write(6,'(10i8)')(isec0(j),j=1,12)
            write(6,'(a,i4)')'input isec1 for record',record
            write(6,'(10i8)')(isec1(j),j=1,24)
            write(6,'(a,i4)')'input isec2 for record',record
            write(6,'(10i8)')(isec2(j),j=1,22)
            write(6,'(a,10g12.4)')' input psec2(1:10):',(psec2(j),j=1,10)  
            write(6,'(2g12.4)')(psec2(j),j=11,10+nmlev*2,2)
         endif

!        save this psec2. it will be copied into every model level field
         do j=1,10+nmlev*2
            ssec2(j)=psec2(j)
         enddo

         if(print)then
!           expand A and B and print them
            do j=1,nmlev
               alev(j)=psec2(10+2*j-1)
               blev(j)=psec2(10+2*j  )      
               write(6,'(i4,2g14.6,f12.1)')j,alev(j),blev(j),(alev(j)+blev(j)*101325.)*0.01
            enddo
         endif

         !  nothing more to be done here. This record is not going to MARS
         if ( isec1(06) == 254 ) go to 1 

      else
         nrec=nrec+1
         npts=isec4(1)
         if(print)then
            call mamemi(field,npts,mmax,mean,mmin)
            write(6,'(/,a,i3.3,2x,14i4,a,2g12.4)')'#',record,isec1(01),isec1(02),isec1(06),isec1(07), &
                   isec1(08),isec1(10),isec1(11),isec1(12),isec1(13),isec1(15),isec1(16),isec1(17), &
                   isec1(21),isec1(24),'    min/max:',mmin,mmax
         endif
!         if(print)then
!            write(6,'(a,i4)')'input isec1 for record',record
!            write(6,'(10i8)')(isec1(j),j=1,24)
!            write(6,'(a,i4)')'input isec2 for record',record
!            write(6,'(10i8)')(isec2(j),j=1,22)
!            write(6,'(a,10g12.4)')' input psec2(1:10):',(psec2(j),j=1,10)  
!         endif
      endif

!     copy input sections isec/psec to output ksec/rsec 
      do j=1,jpis
         ksec1(j)=isec1(j)
         ksec2(j)=isec2(j)
         ksec4(j)=isec4(j)
      enddo
      do j=1,jprs
         rsec2(j)=psec2(j)
      enddo
            
!     for model level fields, add A&B from ssec2 to rsec2. 
      if(ksec1( 7).eq.109)then
!        ksec2(12) should contain the total 'Number of vertical coordinate parameters'
         ksec2(12)=2*nmlev
         do j=1,nmlev*2
            rsec2(10+j)=ssec2(10+j)
         enddo
      else	 
!        set number of vertical coordinate parameters to zero for non-109 fields      
         ksec2(12)=0
      endif

      !
      ! Update table of content
      !

      if( ksec1(18) >= 2 .and. isec1(18) <= 4)then
    	step =isec1(17)
    	step0=isec1(16)
      else
    	step =isec1(16)
    	step0=0
      endif
      test_mars%param = ksec1(6)
      test_mars%table = ksec1(1)
      test_mars%lev   = ksec1(8)      

      !
      ! Accumulation periods with step0 /= 0 cannot yet be handled by MARS
      !
      if ( step0 /= 0 ) then
         write(6,*)'Cannot yet handle different fc lengths',step0,step
         go to 1
      endif 

      !
      ! Check if we should skip this field
      !
      do i=1,max_skip

         ! This is the last skip_field
         if ( skip_field(i)%table == -1 .and.    &
              skip_field(i)%param == -1 .and.    &
              skip_field(i)%lev   == -1 ) EXIT

         ! Skip explicitly named fields

         if ( skip_field(i)%table == test_mars%table .and.   &
              skip_field(i)%param == test_mars%param .and.   &
              skip_field(i)%lev   == test_mars%lev   ) then
            write(6,*)' Skip field ', test_mars
            go to 1 
         endif

         ! Skip leveltypes

         if ( skip_field(i)%param == -1              .and.   &
              skip_field(i)%lev   == ksec1(7)) then
            write(6,*)' Skip levtype ', ksec1(7)
            go to 1 
         endif
      enddo


      select case(ksec1(7))

      case(109)

         do i=1,maxlev_type
            if ( table(i)%levtype == 0              ) EXIT
            if ( ksec1(7) == table(i)%levtype .AND.    &
                 step     == table(i)%step    .AND.    & 
                 step0    == table(i)%step0         ) EXIT
         enddo
    
         if ( i > maxlev_type ) then
            write(6,*)'Increase maxlev_type',i
            call abort
         endif

         table(i)%levtype = ksec1(7)      
         table(i)%levnum  = 0
         table(i)%step    = step
         table(i)%step0   = step0
         table(i)%minlev  = MIN(table(i)%minlev,ksec1(8))
         table(i)%maxlev  = MAX(table(i)%maxlev,ksec1(8))

      case default

         do i=1,maxlev_type
            if ( table(i)%levtype == 0        ) EXIT
            if ( ksec1(7) == table(i)%levtype .AND.    &
                 step     == table(i)%step    .AND.    & 
                 step0    == table(i)%step0   .AND.    &
                 ksec1(8) == table(i)%levnum  ) EXIT
         enddo
         if ( i > maxlev_type ) then
            write(6,*)'Increase maxlev_type',i
            call abort
         endif
         table(i)%levtype = ksec1(7)      
         table(i)%levnum  = ksec1(8)      
         table(i)%step    = step
         table(i)%step0   = step0

      end select

      if ( table(i)%nrec == 0 ) then

         allocate(table(i)%d(maxrec))
      
         ! Fill date information
         table(i)%date = ((ksec1(21)-1)*100+ksec1(10))*10000+ksec1(11)*100+ksec1(12)
         table(i)%time = ksec1(13)*100
         
         write(clev  ,'(i3.3)'     )table(i)%levtype
         write(cnum  ,'(i4.4)'     )table(i)%levnum
         write(cstep0,'(i3.3)'     )table(i)%step0
         write(cstep ,'(i3.3)'     )table(i)%step
         write(cdate ,'(i8.8,i2.2)')table(i)%date,table(i)%time

         table(i)%outfile = 'mars_'//trim(clev  )//'_'     &
                                   //trim(cnum  )//'_'     &
                                   //trim(cdate )//'+'     &
                                   //trim(cstep0)//'-'     &
                                   //trim(cstep )

         if ( step0 == 0 ) then
            table(i)%cstep = trim(cstep)
         else
            table(i)%cstep = trim(cstep0)//'-'//trim(cstep)
         endif

         call pbopen(table(i)%lunout,table(i)%outfile,'w',iret)
         
         write(6,*)' Open      ',trim(table(i)%outfile)

      endif


      ! Check if this item is already in the table

      ii_ind = 0
      do ii=1,table(i)%nrec
         if ( table(i)%d(ii)%param == test_mars%param .and.   &
              table(i)%d(ii)%table == test_mars%table .and.   &
              table(i)%d(ii)%lev   == test_mars%lev   ) ii_ind = ii
      enddo

      if ( ii_ind /= 0 ) then
         write(6,*)' Skip field',test_mars
         go to 1
      endif

      table(i)%nrec = table(i)%nrec + 1
                 ii = table(i)%nrec

      if ( ii > maxrec ) then
         write(6,*)' increase maxrec'
         call abort
      endif

      table(i)%d(ii) = test_mars
       
!     ksec1(01)   =    001
      ksec1(22)   =    098     ! sub_centre should be set to 98 when archiving at ECMWF.
      ksec1(24)   =    001     ! local extension to be used.  see GRIBEX ksec2 definition on the web	
      ksec1(37)   =    001     ! I use the ECMWF standard for operational analyses/forecasts. 
                               ! Should be re-considered

      if     (mars_class.eq.'dk')then
         marcla=103
         ksec1(02)   =    094     ! Copenhagen(DMI) in WMO code table 0
      else if(mars_class.eq.'es')then
         marcla=116
         ksec1(02)   =    082     ! Norrkoping(SMHI) in WMO code table 0
      else if(mars_class.eq.'fi')then
         marcla=104
         ksec1(02)   =    086     ! Helsinki(FMII) in WMO code table 0
      else if(mars_class.eq.'ie')then
         marcla=110
         ksec1(02)   =    082     ! Norrkoping(SMHI) in WMO code table 0
      else if(mars_class.eq.'is')then
         marcla=109
         ksec1(02)   =    082     ! Norrkoping(SMHI) in WMO code table 0
      else if(mars_class.eq.'nl')then
         marcla=112
         ksec1(02)   =    099     ! DeBilt(KNMI) in WMO code table 0
      else if(mars_class.eq.'no')then
         marcla=113
         ksec1(02)   =    088     ! Oslo(met.no) in WMO code table 0
      else if(mars_class.eq.'se')then
         ksec1(02)   =    082     ! Norrkoping(SMHI) in WMO code table 0
         marcla=117
      else
         write(6,'(3a)')'mars_class',mars_class,' not expected. Stop and think!' 
         call abort 
      endif
      ksec1(38)   =    marcla

      if(mars_type.eq.'3v')then
         martyp=005  
      else if(mars_type.eq.'4v')then
         martyp=006  
      else if(mars_type.eq.'fc')then
         martyp=009
      else
         write(6,'(3a)')'mars_type ',mars_type,' not expected. Stop and think!'  
         call abort
      endif
      ksec1(39)   =   martyp

!     ksec1(40)   =   stream.  Daily analysis = 1025   ECMWF convention
      if(mars_stream.eq.'da')then
         marstr=1025
      else
         write(6,'(3a)')'mars_type ',mars_stream,' not expected. Stop and think!'  
         call abort
      endif
      ksec1(40)   =   marstr
      ksec1(41)   =   transfer(mars_exp,ksec1(41))
      ksec1(42)   =    000      !   not used
      ksec1(43)   =    000      !   not used


!     use either 16 or 24 bits for every field - 
!     HIRLAM packs in varying number of bits depending on the accuracy wanted, 
!     I change here to two or three bytes since
!     GRIBEX doesn't like zero bits which is used for some HIRLAM constant fields
      if(ksec4(2).gt.16)then
         ksec4(2)=24
      else
         ksec4(2)=16
      endif

!     checkprint of the output GRIB header sections
      if(print)then
         write(6,'(a,i4)')'output ksec1 for record',nrec
         write(6,'(10i8)')(ksec1(j),j=1,43)
         write(6,'(a,i4)')'output ksec2 for record',nrec
         write(6,'(10i8)')(ksec2(j),j=1,22)
         write(6,'(a,i4)')'output rsec2 for record',nrec
         write(6,'(12f10.2)')(rsec2(j),j=1,10)
         if(ksec1(7).eq.109)write(6,'( 2g12.4)')(rsec2(10+j),j=1,nmlev*2)  
         write(6,'(a,i4)')'output ksec4 for record',nrec
         write(6,'(12i8)')(ksec4(j),j=1,11)
      endif


      lenp=npts
      iret=0
      leng=jpgrib
      call gribex(ksec0,ksec1,ksec2,rsec2,ksec3,rsec3,ksec4,field,lenp,grib,leng,word,'C',iret)
      if(print)write(6,'(a,3i8)')'gribex coding done. record,word,iret=',nrec,word,iret
      if(iret.gt.0)then
         write(6,'(a,i6,a,i3)')'gribex C failed in record=',nrec,' error code=',iret
         write(6,'(a)')'call abort'
         call abort
      endif

      call pbwrite(table(i)%lunout,grib,word*4,iret)
      write(6,*)' Adding to ',trim(table(i)%outfile),test_mars

      go to 1

    2 continue

      if(create_archive_script)then

         !
         !     here follows the creation of the MARS Archive script 'archiving_script.ksh'
         !     ---------------------------------------------------------------------------
   
         !     N.B.!  It is necessary to list the parameters in param exactly in the order 
         !     they were written to the source file. 
         !     Hence it is practical to create the archiving script in here where the order is found out.
         !     the syntax for param is par.tab (parameter code . table 2 version which is 001 for HIRLAM)
         !     each par.tab separated by /
         !

         open(lunarch,file='archiving_script.ksh')

         write(6,'(a)')'archiving_script.ksh will be created.'

         !     write the start of the archiving script to fort.lunarch
         write(lunarch,'(a)')'#!/bin/ksh'
         write(lunarch,'(a)')'set -vx'
         write(lunarch,'(a,i4.4)')
         write(lunarch,'(a)')'cat >  marsarch <<@@'

         !     then write the MARS 'archive' instructions
         do i=1,maxlev_type

         if ( table(i)%levtype == 0 ) cycle

         write(lunarch,'( a)')               'archive,'
         ind1=index(mars_database,'  ')
         write(lunarch,'(3a)')               '    database   =',mars_database(1:ind1-1),','
         write(lunarch,'(3a)')               '    class      =',mars_class,','
         write(lunarch,'(3a)')               '    type       =',mars_type,','
         write(lunarch,'(3a)')               '    stream     =',mars_stream,','
         write(lunarch,'(3a)')               '    expver     =',mars_exp,','
         write(lunarch,'(a,i8.8,a)')         '    date       =',table(i)%date,','
         write(lunarch,'(a,i4.4,a)')         '    time       =',table(i)%time,','
         write(lunarch,'(3a)')               '    step       =',table(i)%cstep,','

         select case (table(i)%levtype)
         case(100)
            write(lunarch,'(a)')             '    levtype    =pl,'
            write(lunarch,'(a,i5.5,a)')      '    level      =',table(i)%levnum,','
         case(109)
            write(lunarch,'(a)')             '    levtype    =ml,'
            write(lunarch,'(a,2(i3.3,a4))')  '    level      =',table(i)%minlev,'/to/',table(i)%maxlev,','
         case default
            write(lunarch,'(a)')             '    levtype    =sfc,'
            write(lunarch,'(a,i5.5,a)')      '    level      =',table(i)%levnum,','
         end select

         cpar = ''
         select case (table(i)%levtype)

         case(109)
            first_lev = table(i)%d(1)%lev
            do ii=1,table(i)%nrec
               if ( table(i)%d(ii)%lev /= first_lev ) exit
               if ( ii > 1 ) cpar = trim(cpar)//'/'
               write(cdum,'(i3.3,a1,i3.3)')table(i)%d(ii)%param,'.',table(i)%d(ii)%table
               cpar = trim(cpar)//trim(cdum)
            enddo
         case default
            do ii=1,table(i)%nrec
               if ( ii > 1 ) cpar = trim(cpar)//'/'
               write(cdum,'(i3.3,a1,i3.3)')table(i)%d(ii)%param,'.',table(i)%d(ii)%table
               cpar = trim(cpar)//trim(cdum)
            enddo
         end select

         write(lunarch,'(3a)')               '    param      =',trim(cpar),','

         write(lunarch,'(3a)')               '    source     ="',trim(table(i)%outfile),'"'

         enddo


         !     write the rest of the archive script to fort.lunarch
               write(lunarch,'(a)')'@@'
               write(lunarch,'(a)')'mars < marsarch'
               write(lunarch,'(a)')'rm -f marsarch'
         !      write(lunarch,'(3a)')'rm -fr ',ut_dir,'  || true'
               write(lunarch,'(a)')'exit'

               write(6,'(a)')'an archiving_script.ksh has been created.'

      endif          !   create_archiving_script



      if ( print ) then

         write(6,*)'Output summary '
         do i=1,maxlev_type
            if ( table(i)%levtype == 0 ) cycle
   
            call pbclose(table(i)%lunout,iret)
   
            write(6,*) table(i)%levtype,table(i)%levnum,table(i)%minlev,table(i)%maxlev
            write(6,*) table(i)%date,table(i)%time,table(i)%nrec
            write(6,*) trim(table(i)%outfile)
            do ii=1,table(i)%nrec
               write(6,*) ii,table(i)%d(ii)%table,table(i)%d(ii)%param,table(i)%d(ii)%lev
            enddo
            write(6,*)
         enddo

      endif

      stop
end program hirmar
 
      !--------------------------------------------------
      !--------------------------------------------------
      !--------------------------------------------------


subroutine mamemi(f,nxny,fmax,fmean,fmin)

      !     just to get the max & min for check print
      implicit none
      integer i,nxny
      real f(*),fmax,fmean,fmin
      fmin = 1.e12
      fmax =-1.e12
      fmean=0.
      do  i=1,nxny
      fmin =min(f(i),fmin)
      fmax =max(f(i),fmax)
      fmean=fmean+f(i)
      enddo
      fmean=fmean/float(nxny)
      return

end subroutine mamemi
 
      !--------------------------------------------------
      !--------------------------------------------------
      !--------------------------------------------------
