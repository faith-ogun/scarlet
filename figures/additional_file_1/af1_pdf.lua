-- Pandoc filter for the Additional file 1 reading PDF (HTML, then WeasyPrint).
--
-- WHY THIS EXISTS. The Word route gave every column the same width on a portrait page, so a
-- ten-column table such as SM1 printed one word per line. This filter shapes the HTML so the
-- stylesheet (af1_pdf.css) can lay the tables out for reading. It changes layout only, never text:
--   - column widths from the markdown separator line are dropped, so the table sizes columns
--     to their content;
--   - a row whose cells after the second are all empty has its second cell spanned across the rest
--     of the table; only the row labelled Notes is shaded, and it is always the table's last row;
--   - a table of five or more columns is marked wide, and its whole section goes on landscape pages;
--   - each "Table SMn." caption becomes an anchor with its number and title, for the bookmarks,
--     the running header and the clickable contents list with page numbers.

local captions = {}

local function sm_caption(p)
  local first = p.content[1]
  if #p.content ~= 1 or not first or first.t ~= "Strong" then return nil end
  local n, rest = pandoc.utils.stringify(first):match("^Table SM(%d+)%.%s*(.*)$")
  if not n then return nil end
  return n, rest:gsub("%.$", "")
end

local function shape_table(tbl)
  local ncol = #tbl.colspecs
  for i, cs in ipairs(tbl.colspecs) do
    tbl.colspecs[i] = { cs[1], pandoc.ColWidthDefault }
  end
  for _, body in ipairs(tbl.bodies) do
    for _, row in ipairs(body.body) do
      local cells, last = row.cells, 0
      for j, c in ipairs(cells) do
        if #c.contents > 0 then last = j end
      end
      -- beige marks the Notes row only, and every table that has one ends with it
      -- (the markdown puts it last). Other rows that fill only their first one or two cells are still
      -- spanned so their text has room, but they stay white like any other row.
      local label = #cells >= 1 and pandoc.utils.stringify(cells[1].contents) or ""
      local is_note = label:match("^[Nn]otes?%f[%A]") ~= nil
      if #cells == ncol and last >= 1 and last <= 2 and ncol - last >= 2 then
        cells[last].col_span = ncol - last + 1
        for j = #cells, last + 1, -1 do table.remove(cells, j) end
        row.attr.classes:insert(is_note and "note" or "span")
      elseif is_note then
        row.attr.classes:insert("note")
      end
    end
  end
  tbl.attr.classes:insert(ncol >= 5 and "wide" or ("cols" .. ncol))
  return tbl, ncol >= 5
end

local function caption_div(p)
  local n, rest = sm_caption(p)
  local inl = p.content[1].content
  -- drop the leading "Table", space, "SMn." and the space after it; keep the title's own formatting
  local title = pandoc.List()
  for i = 5, #inl do title:insert(inl[i]) end
  captions[n] = rest
  local para = pandoc.Para({
    pandoc.Span({ pandoc.Str("Table SM" .. n .. ".") }, { class = "smno" }),
    pandoc.Space(),
    pandoc.Span(title, { class = "smtitle" }),
  })
  return pandoc.Div({ para }, { id = "SM" .. n, class = "smcap", ["data-sm"] = "Table SM" .. n,
                                ["data-bm"] = "SM" .. n .. "  " .. rest })
end

function Pandoc(doc)
  local out = pandoc.List()
  for _, b in ipairs(doc.blocks) do
    if b.t == "HorizontalRule" then
      -- sections are separated by layout, not rules
    elseif b.t == "Para" and sm_caption(b) then
      out:insert(caption_div(b))
    else
      out:insert(b)
    end
  end
  -- group each level-2 heading with what follows, and mark the group wide if any table in it is
  local grouped, cur = pandoc.List(), nil
  for _, b in ipairs(out) do
    if b.t == "Header" and b.level == 2 then
      cur = pandoc.Div({ b }, { class = "sec" })
      if b.identifier == "contents" then cur.attr.classes:insert("toc") end
      grouped:insert(cur)
    elseif cur then
      if b.t == "Table" then
        local t, wide = shape_table(b)
        b = t
        if wide and not cur.attr.classes:includes("wide") then cur.attr.classes:insert("wide") end
      end
      cur.content:insert(b)
    else
      grouped:insert(b)
    end
  end
  -- the contents list: "Table SMn" becomes a link with the title and, in the stylesheet, a page number
  grouped = pandoc.Pandoc(grouped, doc.meta):walk({
    Plain = function(pl)
      local n = pandoc.utils.stringify(pl):match("^Table SM(%d+)$")
      if n and captions[n] then
        return pandoc.Plain({ pandoc.Link({
          pandoc.Span({ pandoc.Str("SM" .. n) }, { class = "tocno" }),
          pandoc.Span({ pandoc.Str(captions[n]) }, { class = "toctitle" }),
        }, "#SM" .. n, "", { class = "tocentry" }) })
      end
    end,
  })
  return grouped
end
