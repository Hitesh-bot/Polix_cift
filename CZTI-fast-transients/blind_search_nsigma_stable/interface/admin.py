from flask import Blueprint, render_template, session, redirect, url_for, flash, request, abort
from .database import AuthDatabaseManager, EventDatabaseManager
from flask_mail import Message
from .config import auth_db_path, event_db_path
import sqlite3

admin_bp = Blueprint('admin', __name__)

auth_db_manager = AuthDatabaseManager(auth_db_path)
event_db_manager = EventDatabaseManager(event_db_path)  # Add EventDatabaseManager instance

@admin_bp.route('/admin')
def admin_dashboard():
    """Admin dashboard route to display user information and their db access logs."""
    conn_auth = auth_db_manager.connect()
    cur_auth = conn_auth.cursor()
    
    # Fetch complete user details
    cur_auth.execute("""
        SELECT users.*, 
               COUNT(changelog.id) as change_count
        FROM users 
        LEFT JOIN changelog ON users.id = changelog.user_id
        GROUP BY users.id
    """)
    users = cur_auth.fetchall()

    # Get selected user from query parameters
    selected_user = request.args.get('user_email', None)

    # Fetch logs for the selected user
    access_logs = {}
    if selected_user:
        # Get logs from auth database
        cur_auth.execute("""
            SELECT *
            FROM db_access_logs 
            WHERE user_email = ? 
            ORDER BY timestamp DESC
        """, (selected_user,))
        auth_logs = cur_auth.fetchall()
        
        # Get logs from event database
        conn_event = event_db_manager.connect()
        cur_event = conn_event.cursor()
        cur_event.execute("""
            SELECT *
            FROM db_access_logs 
            WHERE user_email = ? 
            ORDER BY timestamp DESC
        """, (selected_user,))
        event_logs = cur_event.fetchall()
        conn_event.close()
        
        # Combine and sort logs from both databases
        all_logs = auth_logs + event_logs
        all_logs.sort(key=lambda x: x[1], reverse=True)  # Sort by timestamp
        access_logs[selected_user] = all_logs

    conn_auth.close()
    return render_template('admin.html', users=users, access_logs=access_logs, selected_user=selected_user)


def send_superuser_approval_request(user):
    """Send approval request to the assigned superuser"""
    approve_url = url_for('admin.approve_user', user_id=user['id'], _external=True)
    
    # Get superuser email
    conn = sqlite3.connect(auth_db_path)
    cur = conn.cursor()
    cur.execute("SELECT email FROM users WHERE id=?", (user['superuser_id'],))
    superuser_email = cur.fetchone()[0]
    conn.close()
    
    msg = Message(
        subject=f"New User Approval Request: {user['email']}",
        recipients=[superuser_email],
        html=f"""<p>New user {user['first_name']} {user['last_name']} ({user['email']}) 
              requests approval.</p>
              <p><a href="{approve_url}">Approve User</a></p>
              <p>User details:</p>
              <ul>
                <li>Institute: {user['institute']}</li>
                <li>Designation: {user['designation']}</li>
                <li>Phone: {user['phone']}</li>
              </ul>"""
    )
    from sandesh.app import mail  # Import here to avoid circular import
    mail.send(msg)

def move_user_to_verified(user_id):
    """Move user from unverified to users table"""
    conn = sqlite3.connect(auth_db_path)
    try:
        cur = conn.cursor()
        
        # Get unverified user
        cur.execute('''SELECT * FROM unverified_users WHERE id=?''', (user_id,))
        user = dict(zip([col[0] for col in cur.description], cur.fetchone()))
        
        if not user:
            return None
        
        # Move to users table
        cur.execute('''INSERT INTO users 
                     (first_name, last_name, institute, designation, phone,
                      email, password, role, superuser_id)
                     VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)''',
                  (user['first_name'], user['last_name'], user['institute'],
                   user['designation'], user['phone'], user['email'],
                   user['password'], user['role'], user['superuser_id']))
        
        # Remove from unverified
        cur.execute('''DELETE FROM unverified_users WHERE id=?''', (user_id,))
        conn.commit()
        return user
    except Exception as e:
        conn.rollback()
        raise e
    finally:
        conn.close()

@admin_bp.route('/approve-user/<int:user_id>')
def approve_user(user_id):
    # If not logged in or not a superuser, redirect to login with next parameter
    if 'role' not in session or session['role'] != 'superuser':
        flash('Please log in as a superuser to approve users.', 'warning')
        return redirect(url_for('auth.login', next=request.url))
    try:
        user = move_user_to_verified(user_id)
        if user:
            from auth import send_approval_confirmation
            send_approval_confirmation(user['email'])
            flash("User approved successfully", "success")
        else:
            flash("User not found", "danger")
    except Exception as e:
        flash(f"Approval failed: {str(e)}", "danger")
    return redirect(url_for('admin.dashboard'))