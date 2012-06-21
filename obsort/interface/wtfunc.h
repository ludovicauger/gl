      SUBROUTINE wtfunc(
     $     klog_io, 
     $     CD_CWTLABEL, KWTMETHOD,
     $     KWTPARAM, KWT,
     $     PWTLIST, KWTLIST_LEN,
     $     PWTSCALING, 
     $     kerror_code)
      implicit none
      integer, intent(in)  :: klog_io
      character*(*), intent(in)  :: CD_CWTLABEL
      integer, intent(in)  :: KWTMETHOD, KWTPARAM, KWT
      integer, intent(in)  :: KWTLIST_LEN
      real,    intent(in)  :: PWTLIST(KWTLIST_LEN)
      real,    intent(in)  :: PWTSCALING
      integer, intent(out) :: kerror_code
      END SUBROUTINE wtfunc
