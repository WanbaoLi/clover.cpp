/*!
        @file    tensorProd.h

        @brief   两个费米子场张量积的声明。

        @author  Yusuke Namekawa (namekawa)


*/

#ifndef TENSORPROD_INCLUDED
#define TENSORPROD_INCLUDED

#include "field/field_F.h"

void tensorProd_Field_F(Field_G &, const Field_F &, const Field_F &);
void tensorProd_Field_F(Field_G &, const int mu, const Field_F &, const Field_F &);

#endif
