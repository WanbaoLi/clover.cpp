/*!
        @file    bridge_init_factory.h

        @brief   工厂注册与报告接口

        @author  Tatsumi Aoyama  (aoym)
 */

#ifndef BRIDGE_INIT_FACTORY_INCLUDED
#define BRIDGE_INIT_FACTORY_INCLUDED

#ifdef USE_FACTORY

#ifdef USE_FACTORY_AUTOREGISTER
#else

bool bridge_init_factory();

#endif /* USE_FACTORY_AUTOREGISTER */

#ifdef DEBUG
void bridge_report_factory();

#endif

#endif /* USE_FACTORY */

#endif /* BRIDGE_INIT_FACTORY_INCLUDED */
