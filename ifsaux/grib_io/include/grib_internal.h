      integer, parameter :: jp_bignum = 2147483647

      integer, parameter :: jpack = 400000
      integer nobytes
      integer ngrib(jpack)      ! An automatic array

      integer, parameter :: jpni = 2048
      integer nsec0(2), nsec1(jpni), 
     $     nsec2(22+jpni), nsec3(2), nsec4(jpni)
      real                           
     $     rsec2(10+50)  , rsec3(2), rsec4(0)
      common /grib_internal_I/nsec0, nsec1, nsec2, nsec3, nsec4 
      common /grib_internal_R/              rsec2, rsec3, rsec4
