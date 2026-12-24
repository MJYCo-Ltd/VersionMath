#include <cstdlib>
#include <Math/MemPool.h>
#include "Inc/tlsf.h"

namespace {
const size_t unDefaultSize = 300 * 1024 * 1024;
// tlsf.c uses 30 first-level bits and rounds search sizes to 32 second-level bins.
const size_t maxPoolSize = (size_t(1) << 30) - 1;
const size_t maxAllocationSize = (size_t(1) << 30) - (size_t(1) << 24) - 16;
// Protected by the singleton's mutex; kept outside the exported class for ABI stability.
size_t activeAllocations = 0;
bool releasePending = false;

bool InitSizeLocked(size_t nBytesSize, size_t& m_nBytesSize, size_t& m_nTotalSize,
                    void*& m_pFirstBuffer, std::list<void*>& m_listBuffer)
{
    if (!nBytesSize || nBytesSize > maxPoolSize)
        return false;
    if (nBytesSize > m_nBytesSize)
        m_nBytesSize = nBytesSize;
    if (!m_pFirstBuffer)
    {
        m_pFirstBuffer = malloc(m_nBytesSize);
        if (!m_pFirstBuffer || size_t(-1) == init_memory_pool(m_nBytesSize, m_pFirstBuffer))
        {
            free(m_pFirstBuffer);
            m_pFirstBuffer = nullptr;
            return false;
        }
        m_nTotalSize = m_nBytesSize;
    }
    while (m_nTotalSize < nBytesSize)
    {
        void* area = malloc(m_nBytesSize);
        if (!area)
            return false;
        m_listBuffer.push_back(area);
        add_new_area(area, m_nBytesSize, m_pFirstBuffer);
        m_nTotalSize += m_nBytesSize;
    }
    return true;
}

void ReleaseBuffers(void*& first, std::list<void*>& buffers, size_t& total)
{
    if (first)
    {
        destroy_memory_pool(first);
        free(first);
        first = nullptr;
        for (void* buffer : buffers)
            free(buffer);
        buffers.clear();
    }
    total = 0;
    releasePending = false;
}
}

CMemPool *CMemPool::GetInstance()
{
    static CMemPool pool;
    return &pool;
}

bool CMemPool::InitSize(size_t nBytesSize)
{
    std::lock_guard<std::mutex> lock(m_mtxMemPool);
    return InitSizeLocked(nBytesSize, m_nBytesSize, m_nTotalSize, m_pFirstBuffer, m_listBuffer);
}

void CMemPool::Release()
{
    std::lock_guard<std::mutex> lock(m_mtxMemPool);
    // Vectors and matrices may outlive an explicit Release request.
    if (activeAllocations)
        releasePending = true;
    else
        ReleaseBuffers(m_pFirstBuffer, m_listBuffer, m_nTotalSize);
}

CMemPool::~CMemPool()
{
    std::lock_guard<std::mutex> lock(m_mtxMemPool);
    ReleaseBuffers(m_pFirstBuffer, m_listBuffer, m_nTotalSize);
}

template<typename T>
T *CMemPool::Create(size_t nSize)
{
    if (nSize > maxAllocationSize / sizeof(T))
        return nullptr;
    std::lock_guard<std::mutex> lock(m_mtxMemPool);
    if (!m_pFirstBuffer && !InitSizeLocked(unDefaultSize, m_nBytesSize, m_nTotalSize, m_pFirstBuffer, m_listBuffer))
        return nullptr;

    const size_t bytes = sizeof(T) * nSize;
    T* result = static_cast<T*>(malloc_ex(bytes, m_pFirstBuffer));
    if (!result)
    {
        // Match tlsf.c's ROUNDUP_SIZE and MAPPING_SEARCH before sizing a new area.
        const size_t alignment = 2 * sizeof(void*);
        size_t payload = (bytes + alignment - 1) & ~(alignment - 1);
        if (payload >= 128)
        {
            size_t step = 4;
            for (size_t boundary = 128; payload >= 2 * boundary; boundary *= 2)
                step *= 2;
            payload = (payload + step - 1) & ~(step - 1);
        }
        // process_area consumes three 2-pointer headers plus its 2-pointer area_info.
        const size_t requiredArea = payload + 8 * sizeof(void*);
        const size_t areaSize = m_nBytesSize > requiredArea ? m_nBytesSize : requiredArea;
        void* area = malloc(areaSize);
        if (!area)
            return nullptr;
        m_listBuffer.push_back(area);
        add_new_area(area, areaSize, m_pFirstBuffer);
        m_nTotalSize += areaSize;
        result = static_cast<T*>(malloc_ex(bytes, m_pFirstBuffer));
    }
    if (result)
        ++activeAllocations;
    return result;
}

void CMemPool::Remove(void *pT)
{
    if (!pT)
        return;
    std::lock_guard<std::mutex> lock(m_mtxMemPool);
    if (!m_pFirstBuffer)
        return;
    free_ex(pT, m_pFirstBuffer);
    --activeAllocations;
    if (!activeAllocations && releasePending)
        ReleaseBuffers(m_pFirstBuffer, m_listBuffer, m_nTotalSize);
}

template double* CMemPool::Create<double>(size_t nSize);
template char* CMemPool::Create<char>(size_t nSize);
template double** CMemPool::Create<double*>(size_t nSize);
