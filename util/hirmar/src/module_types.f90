MODULE types

 IMPLICIT NONE

 SAVE

      !
      ! local types
      !

      type type_mars
         integer          ::  date,time,table,param,lev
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

         integer                   :: nrec     = 0
         character(len=200)        :: outfile  =''
         character(len=50 )        :: cstep    =''
         type (type_mars), pointer :: d(:)
         integer                   :: times(24) = -1
         integer                   :: ntimes    =  0
         integer                   :: dates(366)= -1
         integer                   :: ndates    =  0

      end type type_lev

END MODULE types
