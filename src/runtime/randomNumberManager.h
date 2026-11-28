/*!
        @file    randomNumberManager.h

        @brief   随机数管理器的声明。

        @author  Tatsumi Aoyama (aoym)

*/

#ifndef RANDOMNUMBER_MANAGER_INCLUDED
#define RANDOMNUMBER_MANAGER_INCLUDED

#include "runtime/randomNumbers.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! RandomNumbers 的管理器类

/*!
   本类管理 RandomNumbers 类的全局实例。
                                 [7 July 2016 T.Aoyama]

   用法：

     RandomNumberManager::initialize(rng_type, seed);
       -- 用指定种子创建 rng_type 的实例，初始化全局 RNG。

     RandomNumbers* rand = RandomNumberManager::getInstance();
       -- 获取全局 RNG。若尚未初始化，程序将终止。

     RandomNumberManager::reset(seed);
       -- 重置全局 RNG 的状态。

     RandomNumberManager::save_state(filename);
     RandomNumberManager::restore_state(filename);
       -- 将全局 RNG 的状态保存到文件／从文件恢复。

     RandomNumberManager::finalize();
       -- 释放实例，结束全局 RNG。


     RandomNumbers* rand = RandomNumberManager::New(rng_type, seed);
       -- RandomNumbers 类的工厂。新建并返回 rng_type 的实例。
 */

class RandomNumberManager {
  public:
    static const std::string class_name;

  protected:
    Bridge::VerboseLevel m_vl;

  public:
    RandomNumberManager() : m_vl(CommonParameters::Vlevel()) {}

    virtual ~RandomNumberManager() {}

    // 类方法
    static RandomNumbers *getInstance();

    static bool initialize(const std::string &rng_type, unsigned long seed);
    static void finalize();

    static void reset(unsigned long seed);

    static void restore_state(const std::string &filename);
    static void save_state(const std::string &filename);

    // 工厂
    static RandomNumbers *New(const std::string &rng_type, unsigned long seed);

  private:
    // 不可拷贝
    RandomNumberManager(const RandomNumberManager &);
    RandomNumberManager &operator=(const RandomNumberManager &);

  public:
    void set_parameter_verboselevel(const Bridge::VerboseLevel vl) { m_vl = vl; }

  private:
    static RandomNumbers *s_rand;

    static RandomNumbers *factory(const std::string &rng_type, unsigned long seed);
};
#endif
