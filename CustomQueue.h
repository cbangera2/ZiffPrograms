#ifndef CustomQueue_h
#define CustomQueue_h

#include <cstddef>
#include <stdexcept>
#include <vector>

class CustomQueue {
public:
    // The argument is an initial reservation, not a hard capacity. The old
    // implementation used `index & size` with only `size` slots allocated,
    // which could address one element past the end and could overwrite a live
    // queue entry when a cluster exceeded the ring size.
    explicit CustomQueue(std::size_t initial_capacity = 1024) {
        entries.reserve(initial_capacity);
    }

    void push(long x, long y) {
        entries.push_back(Entry{x, y});
    }

    void pop(long &x, long &y) {
        if (empty()) {
            throw std::out_of_range("CustomQueue::pop on an empty queue");
        }
        const Entry &entry = entries[front_index++];
        x = entry.x;
        y = entry.y;
    }

    void clear() {
        entries.clear();
        front_index = 0;
    }

    bool empty() const {
        return front_index == entries.size();
    }

    std::size_t size() const {
        return entries.size() - front_index;
    }

private:
    struct Entry {
        long x;
        long y;
    };

    std::vector<Entry> entries;
    std::size_t front_index = 0;
};

#endif
