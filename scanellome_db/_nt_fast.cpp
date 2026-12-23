// Global direct NT traceback. For ACGT the score equals (m+n)/2 minus
// three times the unit edit count. Ambiguous symbols use Biopython.
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <cstdint>
#include <algorithm>
#include <vector>
using Word = std::uint64_t;
struct Step { Word right, down; };

static int code(char c) {
    switch(c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
    }
}

static void align_nt(const char* a, int m, const char* b, int n,
                     Step* trace, int& same, int& columns) {
    constexpr int bits = 63;  // high bit reserved for carry between blocks
    constexpr Word mask = (Word(1) << bits) - 1;
    const int width = (m + bits - 1) / bits;
    Word masks[4][64] = {}, positive[64], negative[64] = {};
    for (int i=0; i<m; ++i)
        masks[code(a[i])][i/bits] |= Word(1) << (i % bits);
    std::fill(positive, positive+width, mask);
    for (int j=0; j<n; ++j) {
        Word carry=0, hp=1, hm=0;
        auto eqs=masks[code(b[j])];
        for (int w=0; w<width; ++w) {
            Word eq=eqs[w], p=positive[w], v=negative[w];
            Word xv=eq|v, sum=(eq&p)+p+carry;
            carry=sum>>bits;
            Word xh=(sum^p)|eq, ph=v|~(xh|p), mh=p&xh;
            Word plus=(ph<<1)|hp, minus=(mh<<1)|hm;
            hp=(ph>>(bits-1))&1;
            hm=(mh>>(bits-1))&1;
            positive[w]=(minus|~(xv|plus))&mask;
            negative[w]=(plus&xv)&mask;
            trace[j*width+w]={ph,positive[w]};
        }
    }
    int i=m, j=n;
    // First optimal Biopython 1.85 path: horizontal, vertical, diagonal.
    while(i && j) {
        const auto& step=trace[(j-1)*width+(i-1)/bits];
        Word bit=Word(1)<<((i-1)%bits);
        if (step.right & bit) --j;
        else if (step.down & bit) --i;
        else same += a[--i]==b[--j];
        ++columns;
    }
    columns+=i+j;
}

static PyObject* counts(PyObject*, PyObject* args) {
    const char *a, *b;
    Py_ssize_t m,n;
    if (!PyArg_ParseTuple(args,"s#s#",&a,&m,&b,&n)) return nullptr;
    if (m<1 || n<1 || m>4032 || n>4032) Py_RETURN_NONE;
    for(int i=0;i<m;++i) if(code(a[i])<0) Py_RETURN_NONE;
    for(int j=0;j<n;++j) if(code(b[j])<0) Py_RETURN_NONE;
    int same=0, columns=0;
    try {
        thread_local std::vector<Step> trace;
        trace.resize(((m+62)/63)*n);
        Py_BEGIN_ALLOW_THREADS
        align_nt(a, int(m), b, int(n), trace.data(), same, columns);
        Py_END_ALLOW_THREADS
    } catch (const std::bad_alloc&) {
        return PyErr_NoMemory();
    }
    return Py_BuildValue("(ii)",same,columns);
}

static PyMethodDef methods[]={{"counts",counts,METH_VARARGS,"Count exact bases and columns."},{nullptr}};
static struct PyModuleDef module={PyModuleDef_HEAD_INIT,"_nt_fast",nullptr,-1,methods};
PyMODINIT_FUNC PyInit__nt_fast() { return PyModule_Create(&module); }
