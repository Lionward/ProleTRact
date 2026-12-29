import React, { useEffect, useRef, useState } from 'react';
import Icon, { IconName } from './Icon';

/** A header button that opens a small panel; closes on Escape or a click elsewhere. */
const HeaderMenu: React.FC<{
  label: string; icon: IconName; count?: number; className?: string; children: (close: () => void) => React.ReactNode;
}> = ({ label, icon, count, className, children }) => {
  const [open, setOpen] = useState(false);
  const ref = useRef<HTMLDivElement>(null);
  const button = useRef<HTMLButtonElement>(null);
  useEffect(() => {
    if (!open) return;
    const outside = (e: MouseEvent) => { if (!ref.current?.contains(e.target as Node)) setOpen(false); };
    const escape = (e: KeyboardEvent) => { if (e.key === 'Escape') { setOpen(false); button.current?.focus(); } };
    document.addEventListener('mousedown', outside);
    document.addEventListener('keydown', escape);
    return () => { document.removeEventListener('mousedown', outside); document.removeEventListener('keydown', escape); };
  }, [open]);
  return (
    <div className={`header-menu ${className || ''}`} ref={ref}>
      <button type="button" ref={button} className="nav-link-btn" onClick={() => setOpen(o => !o)} aria-expanded={open} title={label}>
        <Icon name={icon} /> <span className="nav-label">{label}</span>{!!count && <span className="header-count">{count}</span>}
      </button>
      {open && <div className="header-menu-body">{children(() => setOpen(false))}</div>}
    </div>
  );
};

export default HeaderMenu;
