/*!
        @file    force_G.cpp

        @brief   规范力基类 Force_G 的实现与工厂注册。

        @author  Yusuke Namekawa (namekawa)


*/

#include "force/force_G.h"

#ifdef USE_FACTORY

#ifdef USE_FACTORY_AUTOREGISTER
#else
// 为所有子类设置工厂

#include "force/force_G_Rectangle.h"

bool Force_G::init_factory() {
    bool result = true;

    result &= Force_G_Rectangle::register_factory();

    return result;
}

#endif /* USE_FACTORY_AUTOREGISTER */

#endif /* USE_FACTORY */
