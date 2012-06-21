program testpr

  print *,"1234567890abcdefghij1234567890abcdefghij"//&
          "1234567890abcdefghij1234567890abcdefghij"//&
          "1234567890abcdefghij1234567890abcdefghij"
  print *,"1111111111aaaaaaaaaa2222222222bbbbbbbbbb"//&
          "3333333333cccccccccc4444444444dddddddddd"//&
          "5555555555eeeeeeeeee6666666666ffffffffff"

  print "(a100)","1234567890abcdefghij1234567890abcdefghij"//&
                 "1234567890abcdefghij1234567890abcdefghij"//&
                 "1234567890abcdefghij1234567890abcdefghij"
  print "(a100)","1111111111aaaaaaaaaa2222222222bbbbbbbbbb"//&
                 "3333333333cccccccccc4444444444dddddddddd"//&
                 "5555555555eeeeeeeeee6666666666ffffffffff"

  write(*,*) "1234567890abcdefghij1234567890abcdefghij"//&
             "1234567890abcdefghij1234567890abcdefghij"//&
             "1234567890abcdefghij1234567890abcdefghij"
  write(*,*) "1111111111aaaaaaaaaa2222222222bbbbbbbbbb"//&
             "3333333333cccccccccc4444444444dddddddddd"//&
            "5555555555eeeeeeeeee6666666666ffffffffff"

  write(*,"(a100)") "1234567890abcdefghij1234567890abcdefghij"//&
                    "1234567890abcdefghij1234567890abcdefghij"//&
                    "1234567890abcdefghij1234567890abcdefghij"
  write(*,"(a100)") "1111111111aaaaaaaaaa2222222222bbbbbbbbbb"//&
                    "3333333333cccccccccc4444444444dddddddddd"//&
                    "5555555555eeeeeeeeee6666666666ffffffffff"

end program testpr
