/*!
        @file    bridgeIO.cpp

        @brief   BridgeIO 的实现：并行环境下可控制日志级别的输出

        @author  Satoru Ueda (maintained by I.Kanamori)
 */

#include "io/bridgeIO.h"
#include "runtime/commonParameters.h"
#include "runtime/threadManager.h"

int Bridge::BridgeIO::m_indent_level = 0;

// C 风格日志输出
// 默认日志级别，进程 0

namespace Bridge {
const std::string BridgeIO::class_name = "BridgeIO";

BridgeIO::BridgeIO(const std::string &filename) {
    os_ = NULL;
    m_node_write = -1;
    init(filename);
}

BridgeIO::BridgeIO(const std::string &filename, int node) {
    os_ = NULL;
    m_node_write = -1;
    init(filename, node);
}

BridgeIO::BridgeIO(const std::string &filename, int node, std::ios_base::openmode mode) {
    os_ = NULL;
    m_node_write = -1;
    init(filename, node, mode);
}

BridgeIO::~BridgeIO() { tidyup_(); }

void BridgeIO::init(const std::string &filename) {
    // 所有进程都打开，默认输出进程为 0
    int this_node = Communicator::self();
    init(filename, this_node, std::ios::out);
    m_node_write = 0; // 强制默认输出进程为 0
}

void BridgeIO::init(const std::string &filename, int node) {
    // 在指定进程中打开，默认输出进程与之一致
    init(filename, node, std::ios::out);
}

void BridgeIO::init(const std::string &filename, int node, std::ios_base::openmode mode) {
    ThreadManager::assert_single_thread(class_name);
    int this_node = Communicator::self();

    push_();

    m_node_write = node;

    if (this_node != node) {
        os_ = NULL;
        return;
    }

    if (filename == "stdout") {
        os_ = new std::ostream(std::cout.rdbuf());
    } else {
        os_ = new std::ofstream(filename.c_str(), mode);
    }

    if (!os_) {
        fprintf(stderr, "%s: init: unable to open log file \"%s\".\n", class_name.c_str(),
                filename.c_str());
        exit(EXIT_FAILURE);

        rewind_();
    }
}

void BridgeIO::init(const std::ostream &ost) {
    int this_node = Communicator::self();
    init(ost, this_node);
}

void BridgeIO::init(const std::ostream &ost, int node) {
    int this_node = Communicator::self();

    push_();
    m_node_write = node;

    if (this_node != m_node_write) {
        os_ = NULL;
        return;
    }

    os_ = new std::ostream(ost.rdbuf());

    if (!os_) {
        fprintf(stderr, "%s: init: unable to open stream.\n", class_name.c_str());
        exit(EXIT_FAILURE);

        rewind_();
    }
}

void BridgeIO::unset() {
    if (os_)
        delete os_;

    rewind_();
}

void BridgeIO::push_() {
    if (os_) {
        *os_ << std::flush;
    }
    os_info info;
    info.os = os_;
    info.node_write = m_node_write;
    stack_.push(info);
}

void BridgeIO::rewind_() {
    if (stack_.size() > 0) {
        os_info info = stack_.top();
        os_ = info.os;
        m_node_write = info.node_write;

        stack_.pop();
    } else {
        os_ = NULL;
    }
}

void BridgeIO::tidyup_() {
    if (os_)
        delete os_;

    while (stack_.size() > 0) {
        std::ostream *otmp = stack_.top().os;
        if (otmp)
            delete otmp;
        stack_.pop();
    }
}

VerboseLevel BridgeIO::set_verbose_level(const std::string &str) {
    ThreadManager::assert_single_thread(class_name);

    if ((str == "Crucial") || (str == "crucial") || (str == "CRUCIAL"))
        return Bridge::CRUCIAL;

    if ((str == "General") || (str == "general") || (str == "GENERAL"))
        return Bridge::GENERAL;

    if ((str == "Detailed") || (str == "detailed") || (str == "DETAILED"))
        return Bridge::DETAILED;

    if ((str == "Paranoiac") || (str == "paranoiac") || (str == "PARANOIAC"))
        return Bridge::PARANOIAC;

    if ((str == "NULL") || (str == "null"))
        return CommonParameters::Vlevel();

    // 安全的默认值
    return Bridge::GENERAL;
}

std::string BridgeIO::get_verbose_level(const VerboseLevel vl) {
    ThreadManager::assert_single_thread(class_name);

    switch (vl) {
    case Bridge::CRUCIAL:
        return "Crucial";

    case Bridge::GENERAL:
        return "General";

    case Bridge::DETAILED:
        return "Detailed";

    case Bridge::PARANOIAC:
        return "Paranoiac";

    default:
        return "NULL";
    }
}

void BridgeIO::crucial(const char *format, ...) {
    VerboseLevel vl = CommonParameters::Vlevel();

    if (vl < Bridge::CRUCIAL)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        va_start(arg, format);
        print(vl, Bridge::CRUCIAL, m_node_write, format, arg);
        va_end(arg);
        if (os_)
            *os_ << std::flush;
    }
}

void BridgeIO::general(const char *format, ...) {
    VerboseLevel vl = CommonParameters::Vlevel();

    if (vl < Bridge::GENERAL)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        va_start(arg, format);
        print(vl, Bridge::GENERAL, m_node_write, format, arg);
        va_end(arg);
    }
}

void BridgeIO::detailed(const char *format, ...) {
    VerboseLevel vl = CommonParameters::Vlevel();

    if (vl < Bridge::DETAILED)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        va_start(arg, format);
        print(vl, Bridge::DETAILED, m_node_write, format, arg);
        va_end(arg);
    }
}

void BridgeIO::paranoiac(const char *format, ...) {
    VerboseLevel vl = CommonParameters::Vlevel();

    if (vl < Bridge::PARANOIAC)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        va_start(arg, format);
        print(vl, Bridge::PARANOIAC, m_node_write, format, arg);
        va_end(arg);
    }
}

// 指定日志级别，进程 0
void BridgeIO::crucial(VerboseLevel vl, const char *format, ...) {
    if (vl < Bridge::CRUCIAL)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        va_start(arg, format);
        print(vl, Bridge::CRUCIAL, m_node_write, format, arg);
        va_end(arg);
        if (m_node_write == Communicator::self() && os_)
            *os_ << std::flush;
    }
}

void BridgeIO::general(VerboseLevel vl, const char *format, ...) {
    if (vl < Bridge::GENERAL)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        va_start(arg, format);
        print(vl, Bridge::GENERAL, m_node_write, format, arg);
        va_end(arg);
    }
}

void BridgeIO::detailed(VerboseLevel vl, const char *format, ...) {
    if (vl < Bridge::DETAILED)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        va_start(arg, format);
        print(vl, Bridge::DETAILED, m_node_write, format, arg);
        va_end(arg);
    }
}

void BridgeIO::paranoiac(VerboseLevel vl, const char *format, ...) {
    if (vl < Bridge::PARANOIAC)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        va_start(arg, format);
        print(vl, Bridge::PARANOIAC, m_node_write, format, arg);
        va_end(arg);
    }
}

// 指定日志级别与进程
void BridgeIO::crucial(VerboseLevel vl, int node, const char *format, ...) {
    if (vl < Bridge::CRUCIAL)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        if (node == m_node_write) {
            va_start(arg, format);
            print(vl, Bridge::CRUCIAL, node, format, arg);
            va_end(arg);
            if ((m_node_write == Communicator::self()) && os_)
                *os_ << std::flush;
        } else {
#ifdef DEBUG
            if (!isOpen()) {
                // 若输出为 stdout，则始终处于打开状态
                // 且 m_node_rank != node 可能是刻意设置
                fprintf(stderr,
                        "BridgeIO::curical: the stream is open for rank %d but specified %d\n",
                        m_node_write, node);
            }
#endif
        }
    }
}

void BridgeIO::general(VerboseLevel vl, int node, const char *format, ...) {
    if (vl < Bridge::GENERAL)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        if (node == m_node_write) {
            va_start(arg, format);
            print(vl, Bridge::GENERAL, node, format, arg);
            va_end(arg);
        } else {
#ifdef DEBUG
            if (!isOpen()) {
                fprintf(stderr,
                        "BridgeIO::general: the stream is open for rank %d but specified %d\n",
                        m_node_write, node);
            }
#endif
        }
    }
}

void BridgeIO::detailed(VerboseLevel vl, int node, const char *format, ...) {
    if (vl < Bridge::DETAILED)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        if (node == m_node_write) {
            va_start(arg, format);
            print(vl, Bridge::DETAILED, node, format, arg);
            va_end(arg);
        } else {
#ifdef DEBUG
            if (!isOpen()) {
                fprintf(stderr,
                        "BridgeIO::detailed: the stream is open for rank %d but specified %d\n",
                        m_node_write, node);
            }
#endif
        }
    }
}

void BridgeIO::paranoiac(VerboseLevel vl, int node, const char *format, ...) {
    if (vl < Bridge::PARANOIAC)
        return;

    va_list arg;

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        if (node == m_node_write) {
            va_start(arg, format);
            print(vl, Bridge::PARANOIAC, node, format, arg);
            va_end(arg);
        } else {
#ifdef DEBUG
            if (!isOpen()) {
                fprintf(stderr,
                        "BridgeIO::paranoiac: the stream is open for rank %d but specified %d\n",
                        m_node_write, node);
            }
#endif
        }
    }
}

std::ostream &BridgeIO::getStream() { return *os_; }

bool BridgeIO::isOpen() { return os_ && *os_; }

void BridgeIO::increase_indent() {
    int ith = ThreadManager::get_thread_id();
    // 省略与 omp barrier 的同步
    // 因为 m_indent_level 只在主线程中使用
    if (ith == 0) {
        ++m_indent_level;
    }
#pragma omp barrier
}

void BridgeIO::decrease_indent() {
    int ith = ThreadManager::get_thread_id();
    // 省略与 omp barrier 的同步
    // 因为 m_indent_level 只在主线程中使用
    if (ith == 0) {
        --m_indent_level;
    }
#pragma omp barrier
}

void BridgeIO::set_indent(const int level) {
    int ith = ThreadManager::get_thread_id();
    // 省略与 omp barrier 的同步
    // 因为 m_indent_level 只在主线程中使用
    if (ith == 0) {
        m_indent_level = level;
    }
#pragma omp barrier
}

inline void BridgeIO::print(VerboseLevel level, VerboseLevel write_level, int node,
                            const char *format, va_list &arg) {
    if ((write_level <= level) && (Communicator::nodeid() == node)) {
        if (!os_) {
            std::cerr << "ERROR: BridgeIO: no output stream." << std::endl;
            exit(EXIT_FAILURE);
        }

        vsprintf(buff_, format, arg);

        for (int i = 0; i < m_indent_level; ++i) {
            *os_ << "  ";
        }

        *os_ << buff_;
#ifdef DEBUG
        *os_ << std::flush;
#endif

        if (!os_->good()) {
            std::cerr << "ERROR: BridgeIO: output failed." << std::endl;
            exit(EXIT_FAILURE);
        }
    }
}

BridgeIO vout;
} // namespace Bridge
