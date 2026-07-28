import React, { useState } from 'react';

export interface Column<T> {
  header: string;
  accessor: keyof T | ((row: T) => React.ReactNode);
  align?: 'left' | 'center' | 'right';
  sortable?: boolean;
  sortKey?: keyof T;
  isMono?: boolean;
  width?: string;
}

interface DataTableProps<T> {
  columns: Column<T>[];
  data: T[];
  keyExtractor: (item: T, idx: number) => string;
  onRowClick?: (item: T) => void;
  renderExpandedRow?: (item: T) => React.ReactNode;
  emptyMessage?: string;
  className?: string;
}

export function DataTable<T>({
  columns,
  data,
  keyExtractor,
  onRowClick,
  renderExpandedRow,
  emptyMessage = 'No records found.',
  className = '',
}: DataTableProps<T>) {
  const [sortCol, setSortCol] = useState<keyof T | null>(null);
  const [sortDir, setSortDir] = useState<'asc' | 'desc'>('desc');
  const [expandedKeys, setExpandedKeys] = useState<Record<string, boolean>>({});

  const handleSort = (col: Column<T>) => {
    if (!col.sortable) return;
    const key = col.sortKey || (typeof col.accessor === 'string' ? (col.accessor as keyof T) : null);
    if (!key) return;

    if (sortCol === key) {
      setSortDir(sortDir === 'asc' ? 'desc' : 'asc');
    } else {
      setSortCol(key);
      setSortDir('desc');
    }
  };

  const toggleExpand = (key: string, item: T) => {
    setExpandedKeys((prev) => ({ ...prev, [key]: !prev[key] }));
    if (onRowClick) onRowClick(item);
  };

  const sortedData = [...data].sort((a, b) => {
    if (!sortCol) return 0;
    const valA = a[sortCol];
    const valB = b[sortCol];
    if (valA === valB) return 0;
    if (valA === null || valA === undefined) return 1;
    if (valB === null || valB === undefined) return -1;
    const res = valA < valB ? -1 : 1;
    return sortDir === 'asc' ? res : -res;
  });

  if (data.length === 0) {
    return (
      <div className="p-8 text-center text-xs font-mono text-ink-500 border border-dashed border-ink-800 rounded-md">
        {emptyMessage}
      </div>
    );
  }

  return (
    <div className={`overflow-x-auto rounded-md border border-ink-800 bg-[#0C101D] ${className}`}>
      <table className="w-full text-xs text-left text-ink-300 border-collapse">
        <thead className="bg-[#151C2E] text-ink-400 uppercase font-mono text-[10px] tracking-wider border-b border-ink-800">
          <tr>
            {renderExpandedRow && <th className="w-8 px-2 py-2.5 text-center"></th>}
            {columns.map((col, idx) => (
              <th
                key={idx}
                style={{ width: col.width }}
                onClick={() => handleSort(col)}
                className={`px-3 py-2.5 font-medium ${
                  col.align === 'right'
                    ? 'text-right'
                    : col.align === 'center'
                    ? 'text-center'
                    : 'text-left'
                } ${col.sortable ? 'cursor-pointer hover:text-algae-400 select-none' : ''}`}
              >
                <div className="inline-flex items-center gap-1">
                  {col.header}
                  {col.sortable && sortCol && (col.sortKey === sortCol || col.accessor === sortCol) && (
                    <span className="text-algae-400">{sortDir === 'asc' ? '▲' : '▼'}</span>
                  )}
                </div>
              </th>
            ))}
          </tr>
        </thead>
        <tbody className="divide-y divide-ink-800/60 font-mono text-xs">
          {sortedData.map((item, idx) => {
            const rowKey = keyExtractor(item, idx);
            const isExpanded = !!expandedKeys[rowKey];

            return (
              <React.Fragment key={rowKey}>
                <tr
                  onClick={() => renderExpandedRow && toggleExpand(rowKey, item)}
                  className={`hover:bg-algae-700/20 transition-colors ${
                    renderExpandedRow ? 'cursor-pointer' : ''
                  } ${isExpanded ? 'bg-algae-700/30' : ''}`}
                >
                  {renderExpandedRow && (
                    <td className="px-2 py-2 text-center text-ink-500 font-bold">
                      {isExpanded ? '▼' : '►'}
                    </td>
                  )}
                  {columns.map((col, cIdx) => {
                    const content =
                      typeof col.accessor === 'function'
                        ? col.accessor(item)
                        : (item[col.accessor] as React.ReactNode);

                    return (
                      <td
                        key={cIdx}
                        className={`px-3 py-2 whitespace-nowrap ${
                          col.align === 'right'
                            ? 'text-right tabular-nums'
                            : col.align === 'center'
                            ? 'text-center'
                            : 'text-left'
                        } ${col.isMono !== false ? 'font-mono' : 'font-sans'}`}
                      >
                        {content}
                      </td>
                    );
                  })}
                </tr>
                {renderExpandedRow && isExpanded && (
                  <tr>
                    <td
                      colSpan={columns.length + 1}
                      className="p-3 bg-ink-950 border-t border-b border-algae-700/40"
                    >
                      {renderExpandedRow(item)}
                    </td>
                  </tr>
                )}
              </React.Fragment>
            );
          })}
        </tbody>
      </table>
    </div>
  );
}
